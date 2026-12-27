"""Fixed exposure lists, CCD astrometry, velocity observations and WD passbands."""
from functools import lru_cache
import numpy as np
from astropy.constants import R_sun,h,c,k_B
from astropy.io.votable import parse_single_table
from astropy.table import Table
from astropy.time import Time
from .inputs import IDS, STARS, PRI, WORK, TESS, rows, epochs, ground, bandpass
from slb.examples import raw,kepler_tars
from slb5_epochs.atmosphere import spectra, integrate
from joint_slb.wd import _bandpass, DATA as TRACKS

@lru_cache(None)
def series(n):
    return {info['section']:(info,d) for info,d in raw(n,kepler_tars())}


def flux(d,band="pdc",allow=0):
    t,y,e=d["time"],d[band],d["e"+band]
    ok=np.isfinite(t+y+e)&(e>0)&((d["flags"]&~allow)==0)
    norm=np.median(y[ok])
    return t[ok],(y[ok]/norm-1)*1e6,e[ok]/norm*1e6


def fronts(n,alternate=False,omit=(),half=2.5,allow=0):
    blocks=[]
    band="sap" if (n==4751561)^alternate else "pdc"
    for j,(s,center) in enumerate(PRI[n]):
        if s in omit: continue
        d=series(n)[s][1]
        t,y,e=flux(d,band,allow)
        use=abs(t-center)<half
        x=t[use]-center
        ref=np.median(y[use][abs(x)>.75])
        # The SAP aperture throughput varies over the quarter.
        scale=1+ref/1e6
        blocks.append(np.column_stack((t[use],(y[use]-ref)/scale,e[use]/scale,x,
                             np.full(len(x),j),np.full(len(x),s))))
    return np.concatenate(blocks)


def bk(t):
    return Time(2455197.5,t,format="jd",scale="tcb").tdb.jd-2454833.


@lru_cache(None)
def astrometry(n):
    star=STARS[n]
    a=Table.read(epochs(star["source_id"]),format="votable")
    assert len(set(a['transit_id']))==len(a)
    out=[]
    mu=np.array([float(star[k]) for k in ("pmra","pmdec")])
    for j,row in enumerate(a):
        assert int(row["source_id"])==int(star['source_id'])
        pf=row['parallax_factor_al']
        t,angle,y,err,col=[np.asarray(row[k][1:10],float) for k in
           ("obs_time_tcb","scan_pos_angle","centroid_pos_al","centroid_pos_error_al","colour_factor_al")]
        use=np.asarray(row["used_by_agis_al"][1:10],bool)
        if not use.any(): continue
        assert np.all(np.isfinite((t+angle+y+err+col+pf)[use])&(err[use]>0))
        days=(t+float(row['obs_time_bary_corr']))/86400e9
        dt=(days+2455197.5-2457936.875)/365.25
        s,f=np.sin(np.radians(angle)),np.cos(np.radians(angle))
        y=y-pf*float(star["tentative_parallax_bias"])-dt*(s*mu[0]+f*mu[1])
        mat=np.column_stack((days,y,err,s,f,dt,col*row["nu_eff_error"],np.full(9,pf),np.full(9,j)))
        out.extend(mat[use])
    out=np.array(out)
    out[:,0]=bk(out[:,0])
    return out


@lru_cache(None)
def velocities(n):
    """Valid barycentric transit RVs and one independent LAMOST visit if present."""
    measurements=[]
    sid=STARS[n]["source_id"]
    for row in rows(epochs(sid,"EPOCH_PARAMETERS_RVS_SINGLE")):
        assert row['source_id']==sid
        if row["rv_validity_flag"]=="true" and row["rv_invalid_reason"]=="0":
            measurements.append([bk(float(row["obs_time_rv"])),float(row["radial_velocity"]),
                                 float(row["radial_velocity_error"]),0.,int(row["outlier_status"])])
    meta=ground(n)
    if meta:
        q,hdr=meta
        # The observatory barycentric correction to the exposure time has
        # a negligible effect on a year-scale orbit. Integrate a zero-point
        # uncertainty of 5 km/s for this single low-resolution measurement.
        t=Time(hdr["DATE-OBS"],scale="utc").tdb.jd-2454833.
        measurements.append([t,float(q['rv']),np.hypot(float(q['rv_err']),5.),1.,0.])
    a=np.array(measurements,dtype=float).reshape(-1,5)
    assert np.isfinite(a).all() and (a[:,2]>0).all()
    return a


def prepare_bands():
    kp=parse_single_table(bandpass()).to_table()
    band=(kp["Wavelength"].quantity.to_value("m"),np.array(kp["Transmission"]))
    assert np.all(np.diff(band[0])>0) and np.max(band[1])<=1
    models=spectra("DA")
    temp=np.array(sorted(set.intersection(*(set(r[2]) for r in models))))
    temp=temp[(temp>=3000)&(temp<=40000)]
    g=np.array([z[0] for z in models])
    assert temp[0]==3000 and temp[-1]==40000
    bbtemp=np.arange(3500.,9001.,10.)
    tables={}
    for label,(w,tr) in {"kp":band,"g":_bandpass("G")}.items():
        light=2*np.pi*c.value/w**4/np.expm1(h.value*c.value/(k_B.value*w*bbtemp[:,None]))
        tables["bb_"+label]=np.log(np.trapezoid(light*tr,w,axis=1))
        z=[]
        for _,wave,m in models:
            grid=np.union1d(w,wave[(wave>=w[0])&(wave<=w[-1])])
            factor=4*np.pi*1e-3*np.interp(grid,w,tr)/(h.value*grid)
            z.append([np.trapezoid(factor*np.interp(grid,wave,m[t]),grid) for t in temp])
        tables["da_"+label]=np.log(z)
    np.testing.assert_allclose(np.exp(tables['da_g'][3,7]),integrate(models[3][1],
                                   models[3][2][temp[7]],'G'),rtol=1.e-11)
    # Cache a fine interpolation grid for the Bédard cooling sequences.
    tracks=[]; grid=np.linspace(np.log(3000),np.log(40000),1201)
    for folder in [TRACKS,TESS/"data/raw/slc6_wd_extension"]:
        for p in sorted(folder.glob("seq_*_thick.txt")):
            mass=float(p.name.split("_")[1])/100.
            m=np.array([[float(x) for x in line.split()] for line in p.read_text().splitlines()[5::3]])[::-1]
            assert (np.diff(m[:,1])>0).all() and m[0,1]<=3000 and m[-1,1]>=40000
            tracks.append((mass,np.interp(grid,np.log(m[:,1]),np.log(m[:,3]/R_sun.cgs.value)),
                           np.interp(grid,np.log(m[:,1]),m[:,4]*1.e-9)))
    mass,radius,age=map(np.array,zip(*tracks))
    assert np.allclose(mass,np.arange(.4,1.31,.05))
    np.savez(WORK/"bands.npz",temp=temp,logg=g,bb=bbtemp,mass=mass,logtemp=grid,
             logr=radius,age=age,**tables)


@lru_cache(None)
def bands():
    if not (WORK/"bands.npz").exists():prepare_bands()
    return dict(np.load(WORK/"bands.npz"))


def wd(m,t,r1,t1):
    """CO-core thick-H R and age, surface gravity, Kepler and Gaia flux ratios."""
    v=bands()
    def interp(tab,y,x,u,w):
        i=np.clip(np.searchsorted(y,u),1,len(y)-1)
        j=np.clip(np.searchsorted(x,w),1,len(x)-1)
        a=(u-y[i-1])/(y[i]-y[i-1])
        b=(w-x[j-1])/(x[j]-x[j-1])
        return ((1-a)*((1-b)*tab[i-1,j-1]+b*tab[i-1,j])+
                a*((1-b)*tab[i,j-1]+b*tab[i,j]))
    def track(k):return interp(v[k],v["mass"],v["logtemp"],m,np.log(t))
    r=np.exp(track("logr"))
    logg=np.log10(27420.*m/r**2)
    def ratio(label):
        value=interp(v["da_"+label],v["logg"],v["temp"],logg,t)
        return (r/r1)**2*np.exp(value-np.interp(t1,v['bb'],v['bb_'+label]))
    return r,logg,ratio("kp"),ratio("g"),track("age")


if __name__=="__main__":
    prepare_bands()
    for n in IDS:
        a=astrometry(n)
        f=fronts(n)
        print(n,len(f),len(a),len(set(a[:,-1])),len(velocities(n)),wd(.6,8000.,1.,5800.))

"""Compact posterior, coverage, sensitivity and conditional observing windows."""
import numpy as np
from astropy.time import Time
from .inputs import IDS,WORK,OUT,write
from .model import KEYS,EXTRA,predict,Model
from .measurements import wd
from .spectra import draw_gamma
from .combine import load,weights,quantile
from .eclipse import CYCLES

TILES=(2.5,5,16,50,84,95,97.5)


def resample(w,count,seed):
    # Stratified inverse-CDF resampling with a fixed random offset.
    u=(np.arange(count)+np.random.default_rng(seed).random())/count
    return np.searchsorted(np.cumsum(w),u).clip(0,len(w)-1)


def stats(x):
    return dict(zip(("p025","p05","p16","p50","p84","p95","p975"),np.percentile(x,TILES)))


def values(n,q,z):
    p,t,h,k,b,node,m,r,temp,m2,logt,pi,a,d,f=q.T[:15]
    rw,fk,fg=q.T[22:25]
    re=np.sqrt(.0018256252122985349*m2*z[:,13])
    _,logg,_,_,age=wd(m2,np.exp(logt),r,temp)
    dur=48*np.sqrt(np.maximum(0,(1+re/r)**2-z[:,11]**2))/z[:,12]
    dur2=48*np.sqrt(np.maximum(0,(1+rw/r)**2-z[:,15]**2))/z[:,16]
    params=dict(period_d=p,front_bkjd=t,h=h,k=k,eccentricity=z[:,5],
                omega_deg=np.degrees(z[:,6]),node_deg=np.degrees(node)%360,
                impact=z[:,11],inclination_distance_deg=np.degrees(np.arcsin(z[:,7])),
                mass_primary_msun=m,radius_primary_rsun=r,temperature_primary_K=temp,
                mass_wd_msun=m2,radius_wd_rsun=rw,temperature_wd_K=np.exp(logt),
                logg_wd_cgs=logg,cooling_gyr=age,parallax_mas=pi,rv_k_kms=z[:,8],
                semimajor_au=z[:,9],photo_mas=z[:,9]*pi*(m2/(m+m2)-fg/(1+fg)),
                einstein_rsun=re,los_au=z[:,13],lens_duration_h=dur,
                rear_delay_d=z[:,14],rear_impact=z[:,15],rear_duration_h=dur2,
                full_depth_ppm=1e6*fk/(1+fk),g_fraction_ppm=1e6*fg/(1+fg),
                limb_u1=2*np.sqrt(a)*d,limb_u2=np.sqrt(a)*(1-2*d),dilution=f,
                white_ppm=np.exp(q[:,15]),red_ppm=np.exp(q[:,16]),tau_d=np.exp(q[:,17]),
                ccd_jitter_mas=np.exp(q[:,18]),fov_jitter_mas=np.exp(q[:,19]))
    if n==7190639:params.update(gamma_kms=q[:,20],rv_jitter_kms=np.exp(q[:,21]))
    return params


def date(t):
    return Time(2454833+t,format="jd",scale="tdb").isot[:16]


def forecast(n,q,z):
    windows=[]
    for kind in ("front","rear"):
        epoch=q[:,1]+(z[:,14] if kind=="rear" else 0.)
        for k in range(0,16):
            t=epoch+k*q[:,0]
            median=np.median(t)
            if not (6430<median<8350):continue
            d=stats(t)
            windows.append(dict(number=n,kind=kind,cycle=k,**d,**{p+"_tdb":date(u) for p,u in d.items()}))
    dates=["2027-05-01","2027-07-01","2027-10-28","2028-05-05","2028-09-01","2029-05-01"]
    t=Time(dates,scale="tdb").jd-2454833.
    vel=predict(q,t)
    return windows,[dict(number=n,tdb=d,kind=typ,**stats(v)) for i,d in enumerate(dates)
             for typ,v in (("orbital",vel[:,i]),("change_from_2027_05_01",vel[:,i]-vel[:,0]),
                           ("change_from_2027_07_01",vel[:,i]-vel[:,1]))]


def coverage(n,a):
    q,z=a["q"],a["z"]
    s=a["stats"]
    pre=weights(a["base"]+a["rv"]-a["proposal"])
    dur=2*np.sqrt(np.maximum(0,1-z[:,15]**2))/z[:,16]
    frac=np.minimum(1,s[:,:,2]/np.maximum(1.e-8,dur[:,None]))
    anygood=np.max(frac,axis=1)>=.70
    for j,k in enumerate(CYCLES):
        if not np.any(s[:,j,1]>0):continue
        c=q[:,1]+z[:,14]+q[:,0]*k
        for typ,w in (("before",pre),("after",a["w"])):
            vals=quantile(c,w,np.array(TILES)/100)
            yield dict(number=n,cycle=k,stage=typ,**dict(zip(stats([1]),vals)),
               geometric=w@(z[:,15]<1+q[:,22]/q[:,7]),sampled=w@(s[:,j,1]>0),
               covered=w@(frac[:,j]>=.70),any_covered=w@anygood,
               t95_if_covered=quantile(np.exp(q[anygood,10]),w[anygood],.95),
               depth95_if_covered=quantile(1e6*q[anygood,23]/(1+q[anygood,23]),w[anygood],.95))


def sensitivity(n,a):
    # Primary-only variants have independent chains. Compare their common
    # primary, velocity and astrometric target before the eclipse factor.
    for tag in ["base","other","narrow","flags"]+(["no15"] if n==7190639 else []):
        f=load(n,tag)
        q,z=f["q"],f["z"]
        pre=f["rv"]-f["proposal"]
        cases={tag:pre}
        if tag=="base":
            cases["no_rv"]=-f["proposal"]
            cases["strict_spectra"]=f["strict"]-f["proposal"]
            if n==7190639:
                cases["spectra_instead"]=f["spectral"]-f["proposal"]
                cases["clean_rv"]=f["clean"]-f["proposal"]
            m=Model(n)
            cases["tighter_stars"]=pre-1.5*np.sum(((q[:,6:9]-m.stellar)/m.sigma)**2,axis=1)
            if n==4751561:
                cases["header_crowding"]=pre+.5*((q[:,14]-.7314)**2-(q[:,14]-.5053)**2)/.065**2
        for name,lw in cases.items():
            yield simple(n,q,z,weights(lw),"pre",name)
    q,z,w=a["q"],a["z"],a["w"]
    for name,lw in (("joint",a["logw"]),("flat_temperature",a["logw"]+q[:,10]),
                    ("no_rear",a["base"]+a["rv"]-a["proposal"])):
        yield simple(n,q,z,weights(lw),"refined",name,a["group"])


def simple(n,q,z,w,stage,name,g=None):
    b=w if g is None else np.bincount(g,weights=w)
    r=dict(number=n,stage=stage,case=name,kish=1/(b@b),max_weight=b.max())
    j=resample(w,65536,91)
    for key,v in (("P",q[j,0]),("front",q[j,1]),("impact",z[j,11]),("mass",q[j,9]),
                  ("radius",q[j,7]),("K",z[j,8]),("twd",np.exp(q[j,10]))):
        for p,x in zip([16,50,84],np.percentile(v,[16,50,84])):r[key+str(p)]=x
    return r


def publish(n,a):
    w,q,z=a["w"],a["q"],a["z"]
    i=resample(w,131072,391+n)
    p=values(n,q[i],z[i])
    j=resample(w,8192,283+n)
    v=q[j].copy();u=z[j].copy()
    v[:,20]=draw_gamma(n,v,n+8)
    prob=np.exp(u[:,1]-np.logaddexp(u[:,1],u[:,2]))
    sign=np.where(np.random.default_rng(3+n).random(len(j))<prob,1,-1)
    # In the paper coordinate convention the positive internal branch has i>90.
    inc=np.degrees(np.arccos(-sign*u[:,7]))
    p["inclination_deg"]=inc
    pp=np.empty((len(v),2))
    for k in range(0,len(v),128):
        a0=v[k:k+128]
        pp[k:k+len(a0)]=predict(a0,a0[:,1],1)[np.arange(len(a0)),np.arange(len(a0))]
    p.update(lens_ppm=pp[:,0],transit_ppm=pp[:,1],net_ppm=pp.sum(axis=1),
             intrinsic_ppm=pp.sum(axis=1)/v[:,14])
    before=weights(a["base"]+a["rv"]-a["proposal"])
    l=resample(before,32768,n+91)
    np.savez(WORK/f"{n}_before.npz",centers=q[l,1]+z[l,14])
    np.savez_compressed(OUT/f"{n}.npz",q=v,z=u,sign=sign,inc=inc,
                        keys=KEYS+["radius_wd","ratio_kp","ratio_g"],extra=EXTRA)
    records=[dict(number=n,parameter=k,**stats(x)) for k,x in p.items()]
    cov=list(coverage(n,a))
    obs,rv=forecast(n,v,u)
    print(n,[(k,np.round(np.percentile(p[k],[16,50,84]),4)) for k in
          ("period_d","mass_wd_msun","rv_k_kms","net_ppm","temperature_wd_K")],np.mean(prob),flush=True)
    return records,cov,obs,rv,list(sensitivity(n,a))


if __name__=="__main__":
    from .rv_checks import predictive
    records=[publish(n,load(n,"refined")) for n in IDS]
    for name,blocks in zip(["posterior","coverage","windows","rv_forecast","sensitivity"],zip(*records)):
        write(OUT/f"{name}.csv",[r for b in blocks for r in b])
    write(OUT/"velocity_ratios.csv",[r for n in IDS for r in predictive(n,load(n,"refined"))])

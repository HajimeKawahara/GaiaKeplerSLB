"""Physical checks of selected single pulses."""
import numpy as np
from scipy.optimize import least_squares
from .archive import RESULTS, rows, write, save, kepler_tars
from .astrometry import CAT, orbit, projected, ep
from .examples import raw
from .pixels import CAD
from .pulse import clean
from .visits import Visits
from scripts.search.selection6 import lead_binary as lb

# Number, quarter, center and (period, e cos w, e sin w, node) for each local fit.
TARGETS = {5015667:(8,754.16,(1029.,-.04,-.08,3.42)),
           4751561:(9,879.65,(1171.,.09,.08,1.26))}


class Window:
    def __init__(self,n,band="pdc",half=2.,allow=0):
        section,self.center,_ = TARGETS[n]
        d = next(x for m,x in raw(n,kepler_tars()) if m["section"]==section)
        t = d["time"]-self.center
        use = (abs(t)<half)&np.isfinite(d[band])&((d["flags"] & ~allow)==0)
        self.t = t[use]
        self.base = np.column_stack([self.t**j for j in range(3)])
        side = abs(self.t)>.52
        self.y = (d[band][use]/np.median(d[band][use][side])-1.)*1.e6
        coef = np.linalg.lstsq(self.base[side],self.y[side],rcond=None)[0]
        self.err = np.std((self.y-self.base@coef)[side],ddof=3)
        self.inv = np.linalg.pinv(self.base)

    def residual(self,h):
        y = self.y-h
        return (y-self.base@(self.inv@y))/self.err

    def pulse(self,v,u=.6):
        c,w,re,b = v
        x,wt = lb.nodes(5)
        z = (self.t[:,None]-c+(x-.5)*CAD)*2/w
        return 1.e6*lb.finite(np.sqrt(b*b+(1-b*b)*z*z),re,.012,u,10)@wt

    def compare(self):
        def profile(name,x):
            if name=="free_shape":
                return self.pulse(x)
            if name=="flat":
                return np.zeros_like(self.t)
            c,a,r,f = x
            dt = self.t-c
            if name=="box":
                left,right = dt+r, r-dt
                return a*np.clip((np.minimum(left,right)+.5*f)/f,0,1)
            z = abs(dt)/np.where(dt<0,r,f)
            return a*np.exp(-(.5*z*z if name=="split_gaussian" else z))
        out = []
        for name in ("flat","split_exponential","split_gaussian","box","free_shape"):
            def fun(x):
                return self.residual(profile(name,x))
            if name=="flat":
                v = np.array([])
            elif name=="free_shape":
                v = least_squares(fun,[.02,.67,.048,.4],
                    bounds=([-.15,.4,.03,0],[.15,1.,.08,.97])).x
            else:
                starts = [0.] if name=="box" else [-.25,0.,.25]
                fits = [least_squares(fun,[t,5300,.33,.065 if name=="box" else .23],
                           bounds=([-.4,0,.005,.005],[.4,20000,1.,1.])) for t in starts]
                v = min(fits,key=lambda q:q.cost).x
            r = fun(v)
            row = dict(model=name,chi2=r@r,dof=len(r)-3-len(v),n=len(r),noise_ppm=self.err)
            if len(v):
                row["center"] = self.center+v[0]
                if name=="free_shape":
                    row.update(width=v[1],re_over_r=v[2],impact=v[3],ppm=max(profile(name,v)))
                elif name=="box":
                    row.update(ppm=v[1],width=2*v[2],ramp=v[3])
                else:
                    row.update(ppm=v[1],rise=v[2],decay=v[3])
            out.append(row)
        return out


def binary(x):
    p,c,h,k,b,m,r,m2,node = x
    a = (lb.GM*(m+m2)*(p/(2*np.pi))**2)**(1/3)
    ci = b*r*lb.R*(1+k)/(a*(1-h*h-k*k))
    K = 2*np.pi/p*lb.AU*a*m2/(m+m2)*np.sqrt((1-ci*ci)/(1-h*h-k*k))
    return lb.Binary(p,h,k,ci,m,K,node,r)


class Joint:
    """Use AL astrometry once. Fit the linear motion, parallax and flux baseline by projection."""
    def __init__(self,n):
        self.n = n
        self.center = TARGETS[n][1]
        self.default = "pdc" if n==5015667 else "sap"
        self.al,self.nccd,self.original_bias = orbit(n)
        self.fits,_ = self.al.solve()
        self.source = next(q for q in rows(CAT/"matches.csv") if int(q["number"])==n)
        keys = ("mass_flame","radius_flame")
        self.mean = np.array([float(self.source[k]) for k in keys])
        self.sig = np.array([.5*(float(self.source[k+"_upper"])-float(self.source[k+"_lower"])) for k in keys])
        self.data = Window(n,self.default)

    def evaluate(self,x,full=False):
        z = binary(x)
        lag = z.nearest()
        a = self.al
        X,Y = z.state(a.t-self.center-x[1]+lag,z.a1)[:2]
        s,c = a.base[:,:2].T
        orbit_al = np.sin(z.node)*(s*X-c*Y*z.ci)+np.cos(z.node)*(c*X+s*Y*z.ci)
        matrix = a.base.copy()
        matrix[:,4] += orbit_al
        matrix /= a.err[:,None]
        y = (a.al-a.base[:,4]*self.bias)/a.err
        beta = np.linalg.lstsq(matrix,y,rcond=None)[0]
        al = matrix@beta-y
        t = self.data.t-x[1]
        # Short integration for optimization. Verify the final model with contact splitting.
        pts,wt = lb.nodes(5)
        d,los = z.distances(t[:,None]+(pts-.5)*CAD+lag)
        re = np.sqrt(lb.LENS*z.m2*los)/z.radius
        h = lb.finite(d,re,z.radius_wd()/z.radius,self.u,9)@wt*1.e6
        h *= self.fraction
        lc = self.data.residual(h)
        prior = (x[5:7]-self.mean)/self.errors
        if not full:
            return np.r_[al,lc,prior]
        h2,peak = lb.exposure(z,t,CAD,self.u,space=18,time=14)
        start,end = z.contact(lag)
        b,los = z.distances(lag)
        h2 *= self.fraction
        q = self.data.residual(h2)
        return dict(period=z.p,epoch=self.center+x[1],e=z.e,omega=np.degrees(z.w)%360,
                inclination=np.degrees(np.arccos(z.ci)),node=np.degrees(z.node)%360,
                K=z.K,primary=z.mass,radius=z.radius,secondary=z.m2,rwd=z.radius_wd(),
                axis=z.a,parallax=beta[4],b=b,lag_s=lag*86400.,separation=los,
                width=end-start,peak_ppm=peak,aperture_peak=peak*self.fraction,fraction=self.fraction,al_chi2=al@al,photo_chi2=q@q,
                prior_chi2=prior@prior,al_n=len(a.t),lc_n=len(t),outer_noise=self.data.err,
                integration_ppm=max(abs(h2-h)),max_residual=max(abs(q)))

    def fit(self,band=None,half=2.,allow=0,u=.6,broad=False,bias=None,fraction=None):
        self.u = u
        band = band or self.default
        self.data = Window(self.n,band,half,allow)
        if fraction is None and self.n==4751561 and band=="sap":
            fraction = float(next(rows(RESULTS/str(self.n)/"scene.csv"))["target_fraction"])
        self.fraction = fraction or 1.
        self.errors = .15*self.mean if broad else self.sig
        self.bias = self.original_bias if bias is None else bias
        opts = []
        for b in [-.42,.42]:
            p,h,k,node = TARGETS[self.n][2]
            seed = [p,.01,h,k,b,*self.mean,.60,node]
            fit = least_squares(self.evaluate,seed,x_scale="jac",ftol=1.e-7,max_nfev=80,
                    bounds=([900,-.12,-.45,-.45,-.97,.6,.65,.3,node-1.],
                            [1300,.12,.45,.45,.97,1.6,1.7,1.28,node+1.]))
            assert fit.success
            opts.append(fit)
        best = min(opts,key=lambda f:f.cost)
        cov = ep.covariance(best)
        err = np.sqrt(np.diag(cov))
        row = self.evaluate(best.x,True)
        row.update(period_err=err[0],epoch_err=err[1],secondary_err=err[7],duration_h=row["width"]*24,
                   delta_sides=abs(2*(opts[1].cost-opts[0].cost)),limb=u,band=band,half=half,allow=allow,
                   bias=self.bias,prior="15 percent" if broad else "FLAME")
        return row,best.x,cov


def spectroscopy(n,sid,x):
    C = TARGETS[n][1]
    from astropy.time import Time
    from .astrometry import epochs
    from scripts.search.selection6 import gaia_rvs as sp, rvs_score as sc
    table = list(rows(epochs(sid,"EPOCH_PARAMETERS_RVS_SINGLE")))
    assert {r["source_id"] for r in table}=={sid}
    valid = sum(r["rv_validity_flag"].lower()=="true" and r["rv_invalid_reason"]=="0" for r in table)
    t = sp.read(epochs(sid,"EPOCH_SPECTRUM_RVS"),[sid])
    t.sort("obs_time_rv")
    times = Time(2455197.5,np.array(t["obs_time_rv"]),format="jd",scale="tcb").tdb.jd-2454833.
    y,err = [np.ma.asarray(t[k],dtype=float).filled(np.nan) for k in ("flux","flux_error")]
    good = np.sum(np.isfinite(y+err)&(err>0.),axis=1)
    use = ((np.asarray(t["normalisation_method"])==3)&~np.asarray(t["is_contaminated"],bool)
           &(good>850)&np.isfinite(times))
    strict = use&(np.asarray(t["deblended_ccds"])==0)&(np.asarray(t["combined_ccds"])>=2)
    z = binary(x)
    out = []
    for name,a in [("standard",use),("strict",strict)]:
        curve = z.state(times[a]-C-x[1]+z.nearest(),z.a1)[-1]/z.K
        ab,_,_ = sc.prepare(y[a],err[a])
        cases,grid,line = sc.profiles(ab,curve,z.K)
        for case,(k,g,s) in cases.items():
            out.append(dict(selection=name,case=case,spectra=len(a),used=a.sum(),valid_rvs=valid,
                       transits=len(table),median_bin_snr=np.nanmedian(y[a]/err[a]),k=k,gamma=g,score=s))
    write(RESULTS/str(n)/"spectra.csv",out)


def forecasts(n,x,cov):
    """Linearized conditional windows. The orbital sign was selected with the Kepler pulse."""
    from astropy.time import Time
    C = TARGETS[n][1]
    p = x[0]
    def center(v):
        z = binary(v)
        return C+v[1]+(ep.fore(z.p,z.e,z.w+np.pi)-z.dt)%z.p
    def rv(v,days):
        z = binary(v)
        return z.state(days-C-v[1]+z.nearest(),z.a1)[-1]
    def stderr(f):
        unit = np.eye(len(x))*np.sqrt(np.diag(cov))*1.e-3
        jac = np.array([(f(x+h)-f(x-h))/(2*h[i]) for i,h in enumerate(unit)])
        return np.sqrt(np.einsum("i...,ij,j...->...",jac,cov,jac))
    def day(t):
        return Time(2454833.+t,format="jd",scale="tdb").tdb.isot[:10]
    out = []
    for i in range(-1,8):
        t = C+x[1]+p*i
        out.append(dict(cycle=i,side="front",bkjd=t,date_tdb=day(t),
                        formal_days=stderr(lambda v:C+v[1]+v[0]*i)))
    # The opposite window ignores the few minutes of light time relative to its many-day error.
    t = center(x)
    out.append(dict(cycle=0,side="rear",bkjd=t,date_tdb=day(t),formal_days=stderr(center)))
    write(RESULTS/str(n)/"windows.csv",out)
    mid = Time("2027-01-01",format="isot",scale="tdb").jd-2454833.
    dates = mid+np.arange(0,1096,10)
    velocities = rv(x,dates)
    errors = stderr(lambda a:rv(a,dates))
    # Propagate both epochs together so the fitted orbit is common to both.
    ref = "2027-05-01"
    i = next(j for j,t in enumerate(dates) if day(t)==ref)
    def change(v):
        y = rv(v,dates)
        return y-y[i]
    changes = stderr(change)
    write(RESULTS/str(n)/"rv_forecast.csv",[dict(date_tdb=day(t),bkjd=t,rv_minus_gamma_kms=y,formal_kms=e,
          reference_tdb=ref,delta_kms=y-velocities[i],delta_formal_kms=s)
          for t,y,e,s in zip(dates,velocities,errors,changes)])
    star = Visits(n)
    rear = star.visit(center(x),.5)
    return dict(rear=rear,closest_front_before=out[0]["bkjd"],closest_front_after=out[2]["bkjd"],
                first=min(d["time"][0] for d in star.curves.values()),
                last=max(d["time"][-1] for d in star.curves.values()))


def run(n):
    joint = Joint(n)
    C = joint.center
    free = [dict(model=k,n_ccd=joint.nccd,**projected(joint.al,f,C)) for k,f in joint.fits.items()]
    write(RESULTS/str(n)/"astrometry.csv",free)
    write(RESULTS/str(n)/"shapes.csv",joint.data.compare())
    base,x,cov = joint.fit()
    trials = [dict(case="reference",**base)]
    save(RESULTS/str(n)/"local_fit.json",clean(dict(names="period dt h k signed_b m1 r1 m2 node_rad".split(),
                                       origin=C,parameters=x.tolist(),covariance=cov.tolist())))
    spectroscopy(n,joint.source["source_id"],x)
    save(RESULTS/str(n)/"coverage.json",clean(forecasts(n,x,cov)))
    variations = [("short",dict(half=1.5)),("long",dict(half=3.)),
                 ("include_flags",dict(allow=8192|1024|128)),("broad",dict(broad=True)),
                 ("zero_bias",dict(bias=0.)),("weak_limb",dict(u=.35)),("strong_limb",dict(u=.85))]
    if n==5015667:
        variations.extend([("SAP",dict(band="sap")),("scene",dict(band="sap",fraction=.966))])
    else:
        variations.extend([("PDCSAP",dict(band="pdc")),("header",dict(fraction=.5053)),
                           ("less_blend",dict(fraction=.8)),("more_blend",dict(fraction=.7))])
    for name,args in variations:
        q,_,_ = joint.fit(**args)
        trials.append(dict(case=name,**q))
        print(name,round(q["period"],2),round(q["secondary"],3),round(q["photo_chi2"],1),flush=True)
    write(RESULTS/str(n)/"joint.csv",trials)


if __name__=="__main__":
    for number in TARGETS:
        run(number)

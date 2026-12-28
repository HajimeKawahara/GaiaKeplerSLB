"""Compare an isolated pulse and eccentric tidal distortion on separate Kepler years."""
import numpy as np
from scipy.optimize import least_squares
from slb.archive import rows, write
from slb.astrometry import ep
from .inputs import OUT, sample
from .light import curve
from .review import visits
from .gaia import solve, velocity, source


def check(k):
    sid = next(r["source_id"] for r in rows(OUT/"counterparts.csv") if int(r["kic"])==k)
    event = next(r for r in rows(OUT/"isolated.csv") if int(r["kic"])==k and r["pixel_ok"]=="True")
    c, d = float(event["bkjd"]),float(event["days"])
    P = float(next(r for r in sample() if int(r["kepid"])==k)["koi_period"])
    t,y,_,_,q = curve(k)
    ph = ((t-c)/P+.5)%1-.5
    m = 160
    x = (np.arange(m)+.5)/m-.5
    def means(use):
        key = ((ph[use]+.5)*m).astype(int)
        return np.array([np.median(y[use][key==i]) for i in range(m)])
    train = means(q<=8)
    test = means(q>=9)
    scale = np.ptp(train)
    def pulse(z):
        offset, length, h, b = z
        a = (x-offset)/length
        edge = np.clip(.5+(.5-abs(a))/.12, 0., 1.)
        return b+h*edge*(.63+.37*np.sqrt(np.maximum(0,1-4*a*a)))
    def wave(phase,e,w,periastron):
        f,g = ep.dynamics.axes(phase,1.,e,w,periastron)
        radius = np.hypot(f,g)
        return g/radius, f/radius+e*np.cos(w), radius
    def tidal(z):
        e,w,periastron,inc,h,b,beaming = z
        sinlon,v,r = wave(x,e,w,periastron)
        return b+h*(1-3*(np.sin(inc)*sinlon)**2)/r**3 + beaming*v
    def model(fun,seeds,bounds):
        def fit(z):
            return least_squares(lambda v:fun(v)-train, z, bounds=bounds, x_scale="jac",max_nfev=300)
        return min(map(fit,seeds), key=lambda f:f.cost).x
    box = model(pulse, [[center,d/P,scale,0.] for center in (0.,-.025,.025)],
                ([-.15,.01,0.,-np.inf],[.15,.25,np.inf,np.inf]))
    par = model(tidal, [[.5,w,b,.8,.1*scale,0.,0.] for w in np.arange(4)*np.pi/4 for b in (-.08,.05)],
                ([.01,-8.,-.25,0.,0.,-np.inf,-scale],[.9,8.,.25,np.pi/2,scale,np.inf,scale]))
    tr,rv,err = velocity(sid)
    u = ((tr-c)/P+.5)%1-.5
    v = wave(u,*par[:3])[1]
    B = np.column_stack([np.ones_like(u),v])
    beta, chi, cov = solve(B,rv,err)
    def rms(z):
        return np.sqrt(np.mean((z-test)**2))
    seq = list(visits(k,c,P,d))
    record = dict(kic=k, period=P, bkjd=c, duration_h=24*d, gravity=source(sid)["logg"],
            visits=len(seq), positive_3=sum(r["z"]>3 for r in seq),
            pulse_rms=rms(pulse(box)), tide_rms=rms(tidal(par)), flat_rms=rms(train.mean()),
            ecc_shape=par[0], omega_rad=par[1], periastron_phase=par[2],
            rv_count=len(rv), K_signed=beta[1], K_err=np.sqrt(cov[1,1]*max(1.,chi/(len(rv)-2))),
            constant_chi=solve(B[:,:1],rv,err)[1], tide_chi=chi)
    return record, x, test, pulse(box), tidal(par), u, rv, err, beta[0]+beta[1]*wave(x,*par[:3])[1]


if __name__=="__main__":
    write(OUT/"heartbeat.csv", [check(k)[0] for k in (8381693,7622059)])

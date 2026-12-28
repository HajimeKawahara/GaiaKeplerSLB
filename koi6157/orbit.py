"""Assess timing, transit geometry and Gaia residuals relative to the released fit."""
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.linalg import cho_factor, cho_solve
from slb.archive import save, write
from joint.primary import predict, representative
from joint.measurements import velocities, astrometry, fronts
from .data import C, D, KOI, S, FRONT, OUT, KIC, dv, WORK

Q, Z = S["q"], S["z"]
X = Q[representative(Q, Z)]


def geometry():
    p = KOI[1]
    ar = (Q[:,6]*(p/365.25)**2)**(1/3)/(Q[:,7]*.004650467260962157)
    duration = 24*p/np.pi*np.arcsin(1/ar)
    a = np.median(ar)

    def overlap(k, hours):
        # Exact circular t14 and area of two intersecting uniform disks.
        angle = np.pi*hours/(24*p)
        b = np.sqrt(max((1+k)**2-(a*np.sin(angle))**2, 0))/np.cos(angle)
        if b>=1+k:
            return 0.
        if b<=1-k:
            return k*k*1e6
        x = (1+b*b-k*k)/(2*b)
        h = np.sqrt(1-x*x)
        return (np.arctan2(h,x)+k*k*np.arctan2(h,b-x)-b*h)/np.pi*1e6

    def deepest(hours):
        return -minimize_scalar(lambda k: -overlap(k,hours), bounds=(1e-5,1), method="bounded").fun

    return dict(a_rstar=a, central_h=np.percentile(duration,[16,50,84]).tolist(),
                max_depth_uniform_ppm=deepest(KOI[2]),
                min_duration_for_184ppm_h=brentq(lambda w:deepest(w)-184.4,.75,5))


def timing():
    records = []
    rear_hits = []
    for rear in (False, True):
        radius = Q[:,22] if rear else np.sqrt(.001825625212298535*Q[:,9]*Z[:,13])
        b, speed = (Z[:,15],Z[:,16]) if rear else (Z[:,11],Z[:,12])
        half = np.sqrt(np.maximum(0,(1+radius/Q[:,7])**2-b*b))/speed
        for k in range(2 if rear else 3):
            epoch = Q[:,1]+k*Q[:,0]+(Z[:,14] if rear else 0.)
            i = np.argmin(abs(C-np.median(epoch)))
            hit = (half>0) & (abs(C[i]-epoch) < half+D/2)
            records.append(dict(conjunction="rear" if rear else "front", cycle=k,
                                median_bkjd=np.median(epoch), koi_cycle=i, koi_bkjd=C[i],
                                koi_minus_model_d=C[i]-np.median(epoch),
                                overlaps=int(sum(hit)), draws=len(Q)))
            if rear:
                rear_hits.append(hit)
    write(OUT/"timing.csv", records)
    t = fronts(KIC)[:,0]
    return dict(period_ratio=np.median(Q[:,0])/KOI[1],
                both_rear=int(sum(rear_hits[0]&rear_hits[1])),
                masked_front_points=int((abs(t[:,None]-C)<.1).any(axis=1).sum()),
                original_front_points=len(t))


def residuals():
    # A free amplitude for the 611 d RV curve and a fitted systemic velocity.
    rv = velocities(KIC)
    t,y,e = rv[rv[:,3]==0,:3].T
    phase = (t-KOI[0])*2*np.pi/KOI[1]
    a = np.c_[t*0+1,predict(X,t)[0],np.sin(phase),np.cos(phase)]
    w = (e**2+np.exp(2*X[21]))**-.5
    checks = []
    for k in (2,3,4):
        f = a[:,:k]*w[:,None]
        cov = np.linalg.inv(f.T@f)
        beta = cov@f.T@(y*w)
        chi = np.sum((f@beta-y*w)**2)
        if k==2:
            base = chi
        checks.append(dict(gaia="RV", units="km/s", count=len(t), added=k-2,
                           delta_chi2=base-chi, parameters=beta[2:].tolist(),
                           sigma=np.sqrt(np.diag(cov))[2:].tolist()))

    # Profile an extra sinusoidal photocentre trajectory about the two possible
    # inclination branches. Keep the noise and nuisance model of joint.verify.
    t,y,e,s,c,dt,col,pf,j = astrometry(KIC).T
    east, north = predict(X,t,2)[0].T
    phase = (t-KOI[0])*2*np.pi/KOI[1]
    sa, ca = np.sin(phase), np.cos(phase)
    f = np.c_[100*s,100*c,100*s*dt,100*c*dt,col,.02*pf]
    noise = np.diag(e**2+np.exp(2*X[18]))+np.exp(2*X[19])*(j[:,None]==j)+f@f.T
    cf = cho_factor(noise)
    for branch in (1,-1):
        if branch<0:
            a,b = np.sin(X[5]),np.cos(X[5])
            u = east*a+north*b
            east,north = 2*a*u-east,2*b*u-north
        v = y-pf*X[11]-s*east-c*north
        for h in (np.c_[s*sa,c*sa],np.c_[s*sa,c*sa,s*ca,c*ca]):
            g = cho_solve(cf,h)
            cov = np.linalg.inv(h.T@g)
            beta = cov@g.T@v
            checks.append(dict(gaia="AL", units="mas", count=len(t), added=h.shape[1],
                               branch=branch, delta_chi2=beta@g.T@v, parameters=beta.tolist(),
                               sigma=np.sqrt(np.diag(cov)).tolist()))
    return checks


def wings():
    # Use the actual DV model shape and solve for its depth with and without
    # the positive template. The offset copy is a sensitivity test.
    a = dv(1)
    records, plot = [], []
    for band in ("PDC","SAP","DV1"):
        phot = fronts(KIC, alternate=band=="SAP")
        stats = []
        for k, q in enumerate((2,8,15)):
            t,y,e = phot[phot[:,4]==k,:3].T
            if band=="DV1":
                sel = (abs(a[:,0]-FRONT[k])<2.5) & np.isfinite(a[:,2]+a[:,3])
                t,y,e = a[sel][:,[0,2,3]].T
                y, e = 1e6*y, 1e6*e
            dt = t-FRONT[k]
            y = y-np.median(y)
            pulse = predict(X,t,1)[0].sum(axis=1)
            pulse /= pulse.max()
            pre, post = [np.interp(t-lag, a[:,0], -a[:,4]*1e6/396.6) for lag in (0.,1.5461)]
            g = np.c_[pulse,-pre,-post]
            base = np.c_[dt**0,dt,dt*dt]
            noise = np.diag(e**2+np.exp(2*X[15]))+np.exp(2*X[16]-abs(t[:,None]-t)/np.exp(X[17]))
            w = cho_solve(cho_factor(noise),np.eye(len(t)))
            l = np.linalg.solve(base.T@w@base,base.T@w)
            r = w-w@base@l
            stats.append((g.T@r@g,g.T@r@y))
            if band=="PDC":
                amp = (pulse@r@y)/(pulse@r@pulse)
                flux = y-base@l@(y-amp*pulse)
                plot.extend(zip(np.full(len(t),k),dt,flux,amp*pulse,-396.6*pre))
        for label, group in (("all",stats),("Q2_Q8",stats[:2]),("Q15",stats[2:])):
            v,b = (np.sum(part,axis=0) for part in zip(*group))
            for indices in ([1],[0],[0,1],[0,1,2]):
                cov = np.linalg.inv(v[np.ix_(indices,indices)])
                val = cov@b[indices]
                row = dict(band=band, subset=label, gain_chi2=val@b[indices])
                for j,idx in enumerate(indices):
                    key = ("pulse","early","late")[idx]
                    row[key+"_ppm"] = val[j]
                    row[key+"_err"] = np.sqrt(cov[j,j])
                records.append(row)
    write(OUT/"wings.csv",records)
    np.save(WORK/"wings.npy",np.array(plot))


def mask_eclipses():
    """Drop the 98 d windows from the joint eclipse factor, retaining its noise fit."""
    from scipy.special import logsumexp
    from joint.eclipse import evaluate, score
    from joint.combine import quantile, weights

    with np.load(WORK.parent/"joint"/"7190639_refined_joint.npz") as f:
        q,z = f["q"],f["z"]
        before = f["base"]+f["rv"]-f["proposal"]
        old = score(q,f["stats"])
    with np.load(WORK.parent/"joint"/"7190639_precision.npz") as f:
        table,precision = f["table"],f["precision"]
    remove = (abs(table[:,0,None]-C)<.1).any(axis=1)
    for j in np.unique(table[remove,4]):
        idx = np.flatnonzero(table[:,4]==j)
        drop = remove[idx]
        w = precision[idx,:len(idx)]
        # Marginalize removed samples using the Schur complement. The retained
        # likelihood is that of the corresponding covariance submatrix.
        cols = w[:,drop]
        factor = np.linalg.solve(w[drop][:,drop],cols.T).T
        table[idx,1] -= factor@table[idx[drop],1]
        precision[idx,:len(idx)] = w-factor@cols.T
    table[remove,2] = 0.
    new = score(q,evaluate(q,z,table,precision))
    for cut, ll in ((False,old),(True,new)):
        w = weights(before+ll)
        yield dict(masked=cut, proposals=len(w), exposures=len(table)-int(cut)*sum(remove),
                   log_ratio=logsumexp(before+ll)-logsumexp(before),
                   period_d=quantile(q[:,0],w)[1], mass_wd=quantile(q[:,9],w)[1],
                   temperature_wd=quantile(np.exp(q[:,10]),w)[1])


if __name__ == "__main__":
    wings()
    write(OUT/"mask.csv",list(mask_eclipses()))
    save(OUT/"orbit.json", dict(**geometry(),**timing(), gaia=residuals()))

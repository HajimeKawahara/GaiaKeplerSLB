"""Local pulse shapes and recurrence in independently normalized SAP and PDCSAP."""
import numpy as np
from .light import CAD, mad


def profile(t, p, s, c, d, span=None):
    """Estimate the positive excess relative to both flanks, in ppm."""
    half = span or max(2*d, .30)
    lo, hi = np.searchsorted(t, [c-half, c+half])
    x = (t[lo:hi]-c)/d
    inside = abs(x) < .5
    n = int(inside.sum())
    if (n < max(3, .60*d/CAD) or min((x < -.58).sum(), (x > .58).sum()) < 5
            or np.diff(x[inside]).max() > max(.30, 2.5*CAD/d)):
        return
    y = np.column_stack([p[lo:hi], s[lo:hi]])
    basis = np.column_stack([np.ones(len(x)), x, x*x])
    outer = abs(x) > .58
    use = outer
    for step in range(3):
        b = np.linalg.lstsq(basis[use], y[use], rcond=None)[0]
        diff = y - basis @ b
        noise = max(1., mad(diff[use, 0]))
        keep = outer & (abs(diff[:, 0]) < 4*noise)
        if (step == 2 or np.array_equal(keep, use)
                or min((keep & (x < 0)).sum(), (keep & (x > 0)).sum()) < 5):
            break
        use = keep
    m = basis[inside].mean(axis=0)
    factor = np.sqrt(1/n + m @ np.linalg.solve(basis[use].T @ basis[use], m))
    u, v = diff[inside].T
    a, sap = u.mean(), v.mean()
    err = noise * factor
    es = max(1., mad(diff[use, 1])) * factor
    linear = y[inside, 0].mean() - m[:2] @ np.linalg.lstsq(basis[use, :2], y[use, 0], rcond=None)[0]
    f = np.median(u)
    contrast = f - max(np.median(diff[(x*sign > .55) & (x*sign < 1.35), 0])
                       if np.any((x*sign > .55) & (x*sign < 1.35)) else f for sign in [-1, 1])
    return dict(n=n, amp=a, err=err, z=a/err, sap=sap, sap_err=es, sap_z=sap/es,
                linear=linear, median=f, contrast=contrast, fraction=(u > 0).mean(),
                drop=(u.sum()-u.max())/(n-1), flat=np.std(u)/noise,
                skew=abs(u[:n//2].mean()-u[-(n//2):].mean())/noise,
                trough=np.percentile(diff[outer, 0], 5)/noise)


def repeated(t, p, s, q, c, period, d, noise):
    """Equal-cycle contrasts. A high shoulder of an eclipse must clear both flanks."""
    if not len(t) or d <= 0 or d > period/2.95:
        return {}
    start = round((t[0]-c)/period)
    cycles = np.rint((t-c)/period).astype(int)-start
    u = ((t-c) - (cycles+start)*period)/d
    inside = abs(u) < 1.5
    x, i = u[inside], cycles[inside]
    b = i*3 + (x+1.5).astype(int)
    size = 3*(cycles[-1]+1)

    def bins(y=None):
        return np.bincount(b, y, minlength=size).reshape(-1, 3)

    count = bins()
    good = (count[:, 1] >= max(2, .62*d/CAD)) & (count[:, [0, 2]].min(axis=1) >= .5*d/CAD)
    # A pair of different quarterly flux levels cannot define a local background.
    qmean = bins(q[inside]) / count.clip(min=1)
    good &= np.ptp(qmean, axis=1) == 0
    if good.sum() < 2:
        return {}

    def means(y):
        return (bins(y[inside])[good] / count[good]).T
    a, center, b0 = means(p)
    l, middle, r = means(s)
    z = center - (a+b0)/2
    sap = middle - (l+r)/2
    n = len(z)
    expected = np.sqrt(np.sum(noise[qmean[good, 1].astype(int)]**2 *
                               ((1/count[good]) @ np.array([.25, 1., .25]))))
    err = max(expected, np.std(z, ddof=1)*np.sqrt(n))
    left, right = float(np.mean(center-a)), float(np.mean(center-b0))
    return dict(cycles=n, positive=int((z>0).sum()), sap_positive=int((sap>0).sum()),
                amplitude=z.mean(), uncertainty=err/n, sn=z.sum()/err, sap=sap.mean(),
                weak_side=min(left, right), drop_z=(z.sum()-z.max())/err*np.sqrt(n/(n-1)),
                med=np.median(z))


def local_noise(p, q):
    result = np.full(18, np.inf)
    for i in np.unique(q):
        result[i] = max(1., mad(np.diff(p[q == i])) / np.sqrt(2.))
    return result

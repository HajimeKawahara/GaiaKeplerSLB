"""Diagnostic figures and predictive changes in orbital velocity."""
import matplotlib.dates as md
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from scipy.linalg import cho_factor, cho_solve
import numpy as np
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric

from .followup import OUT, WORK, KIC, SURVEY, CENTER, STAR, draws, rows, write, model, primary
from joint.measurements import series, flux
from joint.posterior import stats
from slb.pixels import CAD

INK, TEAL, BLUE, GOLD, GREY = "#162f45", "#00786b", "#316cb0", "#c35b15", "#667788"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": "#94a9b7", "xtick.color": INK,
    "ytick.color": INK, "legend.frameon": False, "legend.fontsize": 9, "axes.titleweight": "bold",
    "pdf.fonttype": 42, "axes.axisbelow": True, "axes.titlepad": 9, "axes.titlelocation": "left"})


def table(name):
    return list(rows(OUT/(name+".csv")))


def array(data, key):
    return np.array([float(r[key]) for r in data])


def page(title, note, titles):
    n = len(titles)//2
    fig, grid = plt.subplots(n, 2, figsize=(11, 3.27*n+1.8))
    fig.subplots_adjust(left=.085, right=.967, top=1-1.30/fig.get_figheight(),
                        bottom=.81/fig.get_figheight(), wspace=.29, hspace=.64)
    fig.text(.045, 1-.24/fig.get_figheight(), "KEPLER    /    KIC 2161250                                      GAIA DR4   ·   2051797656466491520",
             color=TEAL, fontsize=10, weight="bold")
    fig.text(.045, 1-.62/fig.get_figheight(), title, fontsize=19, weight="bold")
    fig.text(.046, 1-.90/fig.get_figheight(), note, fontsize=10.5, color=GREY)
    for i, (ax, name) in enumerate(zip(grid.flat, titles)):
        ax.set_title(chr(65+i)+"    "+name, fontsize=12)
        ax.grid(axis="y", color="#d8e1e6", lw=.7)
    return fig, grid.flat


def light(ax, t, y, center, dx, pulse, label, color):
    dt = (t-center)*24
    ax.axhline(0, color=GREY, lw=.8)
    ax.scatter(dt, y, c="#a9b8c5", s=9, linewidths=0)
    for start in np.arange(-48, 48, 3):
        keep = (dt >= start) & (dt < start+3)
        if keep.sum() > 2:
            ax.plot(dt[keep].mean(), y[keep].mean(), "o", color=INK, ms=4)
    ax.plot(dx*24, pulse, c=color, lw=2.3)
    ax.set(xlim=(-36, 36), xticks=np.arange(-36, 37, 12), ylabel="Relative flux (ppm)",
           xlabel=f"Hours from BKJD {center:.3f}")
    ax.text(.025, .94, label, transform=ax.transAxes, color=color, va="top", fontsize=9.5)


def evidence():
    fig, axes = page("Where did the pulse come from?",
        "A single brightening is consistent with the Gaia orbit. The secondary dip and the velocity curve remain uncertain.",
        ["Q8    Pulse and joint model", "Q14    Selected dip and local fit", "Q8    Difference image",
         "Q8    Two stars fitted together", "Gaia    Leave one scan group out", "Kepler    Search for a secondary",
         "Gaia    Ca II line shifts", "Gaia    Phase of the predicted orbit"])
    a, b, c, d, e, f, g, h = axes
    q, z = draws()
    x = q[primary.representative(q, z)]
    phot = model.Model(KIC).phot
    t = phot[:, 0]
    p = model.predict(x, t, 1)[0].sum(axis=1)
    trend = primary.baseline(phot, x, p)[0]
    grid = np.linspace(-1.6, 1.6, 1001)
    light(a, t, (phot[:, 1]-trend)/(1+trend*1e-6), CENTER, grid,
          model.predict(x, CENTER+grid, 1)[0].sum(axis=1), "3 h bins", TEAL)

    center = 1324.10
    t, y, err = flux(series(KIC)[14][1])
    good = abs(t-center) < 3
    t, y, err = t[good], y[good], err[good]
    r = next(r for r in rows(SURVEY/"eclipse_noise.csv") if r["quarter"] == "14")
    sw, sr, tau = [float(r[k]) for k in ("white", "red", "tau")]
    cov = np.diag(err**2+sw**2)+sr**2*np.exp(-abs(t[:, None]-t)/tau)
    box = lambda u: np.clip(.5+(.61-abs(u))/CAD, 0, 1)
    design = np.c_[np.vander(t-center, 3), -box(t-center)]
    inv = cho_solve(cho_factor(cov), design)
    fit = np.linalg.solve(inv.T@design, inv.T@y)
    light(b, t, y-design[:, :-1]@fit[:-1], center, grid, -fit[-1]*box(grid), "3 h bins", GOLD)

    data = table("difference")
    pic = array(data, "excess_ppm").reshape(4, 5)
    c.grid(False)
    im = c.imshow(pic, origin="lower", cmap="Blues", vmin=-180, vmax=1700)
    for r in data:
        if int(r["aperture"]):
            c.add_patch(Rectangle((int(r["col"])-.5, int(r["row"])-.5), 1, 1, ec=TEAL, fc="none", lw=2))
    for key, color, marker, label in [("target", "#eeaa00", "+", "Target"), ("neighbor", GOLD, "o", "Neighbor")]:
        c.plot(float(data[0][key+"_x"]), float(data[0][key+"_y"]), marker,
               ms=10, c=color, mfc="none", mew=2, label=label)
    c.legend(loc="upper left", ncol=2, handletextpad=.2)
    c.set(xlabel="Stamp column", ylabel="Stamp row", yticks=range(4))
    fig.colorbar(im, ax=c, label="Excess (ppm)", pad=.03)

    data = table("two_sources")
    pos = np.arange(4)
    d.axvline(0, color=GREY, lw=1)
    for key, label, off, col in [("target", "Target", .12, TEAL), ("neighbor", "Neighbor", -.12, GOLD)]:
        r = [next(a for a in data if a["case"] == mode) for mode in ("linear", "no_plane", "quadratic", "omit_12")]
        mid = array(r, key+"_ppm")
        err = np.array([mid-array(r, key+"_lo"), array(r, key+"_hi")-mid])
        d.errorbar(mid, 3-pos+off, xerr=err, c=col, fmt="o", ms=4, capsize=2, label=label)
    d.set(yticks=pos, yticklabels=["Omit (2, 2)", "Quadratic", "No plane", "Standard"],
          xlabel="Signed aperture contribution (ppm)", ylim=(-.5, 4.0))
    d.legend(ncol=2, loc="upper center")

    data = table("astrometry")
    base = lambda k: next(r for r in data if r["case"] == k and int(r["omitted"]) == -1 and float(r["floor_mas"]) == 0)
    for key, col, label in [("free", BLUE, "Free orbit"), ("timed", TEAL, "Q8 time and edge-on")]:
        sub = [r for r in data if r["case"] == key and int(r["omitted"]) >= 0]
        e.scatter(array(sub, "omitted")+1, array(sub, "period_d"), c=col, alpha=.66, s=14, linewidths=0, label=label)
        e.axhline(float(base(key)["period_d"]), lw=1, c=col)
    e.set(xlabel="Omitted group in time order", ylabel="Best period (days)", ylim=(1194, 1251))
    e.legend(loc="lower center", ncol=2)

    null = array(table("eclipse_null"), "max_dip")
    peak = float(table("eclipse_scan")[0]["score"])
    f.hist(null, bins=52, color="#8db2c9", density=True)
    f.axvline(peak, color=GOLD, lw=2)
    f.text(.96, .9, f"Q14   {peak:.2f}\n{np.mean(null>=peak):.1%} exceed", va="top", ha="right", transform=f.transAxes, color=GOLD)
    f.set(xlabel="Largest dip score per simulated search", ylabel="Probability density")

    for ax, name, key, label, ref in [(g, "signed_amplitude", "k_kms", "Signed amplitude (km/s)", 6.4836),
                                      (h, "phase", "shift_cycles", "Time shift (orbital cycles)", 0)]:
        ax.axhline(0, color=GREY, lw=.7)
        ax.axvline(ref, ymin=.15, c=INK, ls=":", lw=1.3)
        data = table(name)
        for kind, color, legend in [("all", BLUE, "All 52"), ("strict", TEAL, "Strict 32"), ("excluded", GOLD, "Other 20")]:
            sub = [r for r in data if r["sample"] == kind]
            ax.plot(array(sub, key), array(sub, "log_vs_zero"), c=color, lw=1.7, label=legend)
        ax.set(xlabel=label, ylabel="Δ ln L vs constant")
        if ax is g:
            ax.set_xlim(-40, 60)
        ax.legend(ncol=3, loc="lower left", handlelength=1.1, columnspacing=1.1)
        ax.margins(y=.24)
    return fig


def forecast():
    fig, axes = page("What can a second observing season test?",
        "Predictions assume that Q8 was a lensing event in the fitted orbit. Shaded intervals contain 68% of the draws.",
        ["Companion mass and radius", "Companion mass across models",
         "Next pulse    Cycle 5 after Q8", "Velocity change from 1 May 2027"])
    a, b, c, d = axes
    with np.load(WORK/"predictions.npz") as f:
        fits = dict(f)
    colors = dict(survey=BLUE, mist=TEAL, dark=GOLD)
    labels = dict(survey="Survey WD", mist="MIST + WD", dark="Free radius")
    for key in ("dark", "mist", "survey"):
        q = fits[key]
        a.scatter(q[::2, 9], q[::2, 22], s=4, alpha=.16, linewidths=0, c=colors[key], rasterized=True)
        a.plot([], [], "o", c=colors[key], label=labels[key])
    a.set(xlabel="Companion mass (solar masses)", ylabel="Radius (solar radii)")
    a.legend(loc="upper left", handlelength=1.)
    params = {r["case"]: r for r in table("parameters") if r["parameter"] == "m2"}
    for j, key in enumerate(("survey", "survey_no_eclipse", "mist", "mist_no_eclipse", "dark", "dark_area")):
        row = params[key]
        color = colors[key.split("_")[0]]
        for lo, hi, width in [("p025", "p975", 1.), ("p16", "p84", 3.)]:
            b.plot([float(row[lo]), float(row[hi])], [5-j]*2, lw=width, color=color)
        b.plot(float(row["p50"]), 5-j, "o", color=color, ms=6, mec="white")
    b.set(yticks=range(5,-1,-1), yticklabels=["Survey WD", "No eclipse", "MIST + WD", "No eclipse", "Free radius", "Free area"],
          ylim=(-.6, 5.6), xlabel="Companion mass (solar masses)")
    month = Time(np.arange("2027-01", "2030-01", dtype="datetime64[M]").astype("datetime64[D]"), scale="tdb")
    sky = SkyCoord(float(STAR["ra"]), float(STAR["dec"]), unit="deg")
    # Geometric elongation at the geocenter, evaluated entirely in TDB.
    sun = get_body_barycentric("sun", month)-get_body_barycentric("earth", month)
    angle = SkyCoord(sun).separation(sky).deg
    bins = month.jd-2454833.
    dates = month.to_datetime()
    visits = []
    for key, q in fits.items():
        t = q[:, 1]+5*q[:, 0]
        v = model.predict(q, bins)
        dv = v-v[:, 4, None]
        p = np.histogram(t, bins=bins)[0]/len(t)
        for j, day in enumerate(month.isot[:-1]):
            visits.append(dict(case=key, tdb=day[:10], sun_distance_deg=angle[j],
                               pulse_in_month=p[j], **stats(dv[:, j])))
        if key in colors:
            lo, mid, hi = np.percentile(dv, [16, 50, 84], axis=0)
            c.stairs(100*p, md.date2num(dates), color=colors[key], label=labels[key], lw=1.9)
            d.plot(dates, mid, color=colors[key], lw=2)
            if key != "mist":
                d.fill_between(dates, lo, hi, color=colors[key], alpha=.15, lw=0)
    write(OUT/"schedule.csv", visits)
    c.set(xlim=(dates[6], dates[20]), xlabel="Calendar month (TDB)", ylabel="Pulse center in month (%)")
    c.legend(loc="upper left")
    d.set(xlim=(dates[2], dates[28]), xlabel="Month start (TDB)", ylabel="ΔRV (km/s)")
    for i in (4, 20):
        d.axvline(dates[i], color=INK, lw=1., ls=":")
    for ax, step in [(c, 3), (d, 6)]:
        ax.xaxis.set_major_locator(md.MonthLocator(bymonth=range(1, 13, step)))
        ax.xaxis.set_major_formatter(md.DateFormatter("%b\n%Y"))
    return fig


if __name__ == "__main__":
    with PdfPages(OUT/"diagnostics.pdf", metadata={"Title": "KIC 2161250", "CreationDate": None}) as pdf:
        for name, make in [("evidence", evidence), ("forecast", forecast)]:
            figure = make()
            figure.savefig(OUT/(name+".png"), dpi=160)
            pdf.savefig(figure, dpi=180)
            plt.close(figure)

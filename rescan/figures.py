"""Plot the paired injection results and selected pulse diagnostics."""
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from slb.inventory import contents, paths
from slb.pixels import check, read
from .review import load, indexed
from .search import OUT, cached

NAVY, TEAL, ORANGE, GRAY = "#193653", "#00857b", "#c95025", "#60748a"
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#ccd6e0",
                     "font.size": 10, "text.color": NAVY, "axes.labelcolor": GRAY,
                     "xtick.color": GRAY, "ytick.color": GRAY, "axes.titlecolor": NAVY,
                     "axes.titleweight": "bold", "legend.frameon": False, "axes.titlepad": 10})


def phases():
    from slb.archive import PILOT
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.1), width_ratios=[1.15,1,1])
    fig.subplots_adjust(left=.068, right=.98, top=.72, bottom=.17, wspace=.35)
    fig.text(.068, .912, "How well does Gaia constrain a single pulse?", fontsize=16, weight="bold")
    fig.text(.068, .84, "Each phase has a new orbit fit. The shaded regions span 15 shifts. Counts exclude the pilot and fits at the boundary.",
             color=GRAY)
    table = [r for r in load("epoch_shifts") if r["sign"] == "1" and int(r["number"]) not in PILOT]
    a = axes[0]
    a.set_title("Two Q8 events", loc="left")
    for k,col in (("5015667",NAVY), ("2161250",TEAL)):
        x,y = np.array(sorted((float(r["shift"]),float(r["delta"])) for r in table if r["number"]==k)).T
        a.plot(x,y,".-",c=col,ms=7,lw=1.2,label="KIC "+k)
        a.scatter(0,y[x==0],s=56,fc=col,ec="white",lw=1.,zorder=5)
    a.set(xlabel="Time shift / catalog period", ylabel="Increase in χ²", ylim=(-1.,30.))
    a.legend(loc="upper center", fontsize=8, ncol=2, columnspacing=1, handlelength=1.5)
    for ax, mission in zip(axes[1:], ("Kepler","K2")):
        best = defaultdict(dict)
        for r in table:
            if r["mission"] == mission and r["locked_bound"]=="False" and r["converged"]=="True":
                stars = best[float(r["shift"])]
                k = r["number"]
                stars[k] = min(stars.get(k,np.inf),float(r["delta"]))
        limits = np.linspace(0,20,401)
        def totals(phase):
            return np.searchsorted(sorted(best[phase].values()), limits, side="right")
        comparison = np.array([totals(j/16) for j in range(-7,9) if j])
        ax.fill_between(limits,comparison.min(0),comparison.max(0),color="#d8e3eb")
        ax.plot(limits,np.median(comparison,axis=0),ls="--",lw=1.3,color=GRAY,label="Shift median")
        ax.step(limits,totals(0),where="post",lw=1.8,color=ORANGE,label="Observed time")
        ax.set(xlabel="Maximum increase in χ²", ylabel="Stars", xlim=(0,20), ylim=(0,None))
        ax.set_title(mission+"   ·   isolated rises", loc="left")
    axes[1].legend(loc="upper left",fontsize=8)
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e6ecf0")
    fig.savefig(OUT/"phases.png",dpi=155)
    plt.close(fig)


def recovery():
    fig, (axes, gains) = plt.subplots(2, 2, figsize=(11.2, 7.5), sharey="row", sharex="col", height_ratios=[1.6, 1])
    fig.subplots_adjust(left=.083, right=.98, top=.845, bottom=.103, wspace=.09, hspace=.34)
    fig.text(.083, .95, "Recovery of injected pulses", fontsize=17, weight="bold")
    fig.text(.083, .909, "Same stars and times. The dotted line uses morphology alone at the original positive trigger count.",
             color=GRAY, fontsize=10.5)
    table = load("injections")
    for ax, bottom, mission in zip(axes, gains, ("Kepler", "K2")):
        count = defaultdict(lambda: np.zeros(4))
        for r in table:
            if r["mission"] == mission and r["cycles"] == "all":
                count[int(r["ppm"])] += [int(r[k]) for k in ("clean","clean_old","clean_union","clean_isolated")]
        x = sorted(count)
        n, old, both, last = np.array([count[a] for a in x]).T
        ax.set_title(f"{mission}   ·   {int(n[0]):,} windows", loc="left")
        ax.set_xscale("log", base=2)
        ax.fill_between(x, old/n, both/n, color=TEAL, alpha=.10)
        for y, col, marker, label in ((both, TEAL, "o", "Combined"), (old, NAVY, "s", "Original"),
                                      (last, ORANGE, "^", "Isolated pulses")):
            ax.plot(x, y/n, color=col, lw=2.1, marker=marker, ms=6, label=label,
                    linestyle="--" if col == ORANGE else "-")
        gain = {int(r["ppm"]): r for r in load("gain") if r["mission"] == mission and r["rule"] == "initial"}
        equal = [int(gain[v]["up_matched"]) for v in x]
        ax.plot(x, equal/n, color=GRAY, lw=1.9, marker="D", ms=4, label="Equal count", ls=":")
        ax.set(xticks=x, xticklabels=[f"{a:,}" for a in x], ylim=(0, 1.02))
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e6ecf0")
        ax.text(1000, (old[2]+both[2])/(2*n[2]), f"+{100*(both[2]-old[2])/n[2]:.1f} pp",
                ha="center", va="center", color=TEAL, weight="bold", fontsize=9,
                bbox=dict(facecolor="white", edgecolor="none", pad=1))
        bottom.set_title("Gain from adding the new search", loc="left", fontsize=11)
        for prefix, color, marker, label in (("", TEAL, "o", "First pass"), ("support_", ORANGE, "^", "After cuts")):
            y, lo, hi = np.array([[float(gain[v][prefix+k+"_pp"]) for v in x]
                                  for k in ("gain", "lower", "upper")])
            bottom.errorbar(x, y, yerr=[y-lo, hi-y], marker=marker, ms=5, capsize=3, color=color,
                            label=label, lw=1.6)
        bottom.grid(axis="y", color="#e6ecf0")
        bottom.set(xlabel="Injected peak (ppm)", ylim=(-1., 32), yticks=[0, 10, 20, 30])
    axes[0].set_ylabel("Fraction recovered")
    axes[1].legend(loc="upper left", handlelength=2.6, fontsize=9)
    gains[0].set_ylabel("Percentage points")
    gains[0].legend(loc="upper right", ncol=2, fontsize=9)
    fig.text(.083, .015, "After cuts compares original support with the union of support and isolated pulses. "
             "Bars show 95% target bootstrap intervals.", color=GRAY, fontsize=9.1)
    fig.savefig(OUT/"recovery.png", dpi=175)
    plt.close(fig)


def trace(ax, t, y, c, w, label, color, bins=60):
    # A line through the median of each flank is only for display.
    x = t-c
    left = (x > -1.8*w) & (x < -.65*w)
    right = (x > .65*w) & (x < 1.8*w)
    b = np.polyfit([np.median(x[a]) for a in (left, right)], [np.median(y[a]) for a in (left, right)], 1)
    edges = np.linspace(-1.5*w, 1.5*w, bins+1)
    count = np.histogram(x, edges)[0]
    avg = np.histogram(x, edges, weights=y-np.polyval(b, x))[0]/count.clip(min=1)
    ax.plot((edges[1:]+edges[:-1])/2, np.where(count, avg, np.nan), color=color, lw=1.35, label=label)
    ax.set_xlim(edges[0], edges[-1])


def signals():
    fig, ax = plt.subplots(3, 2, figsize=(11.7, 10.8))
    fig.subplots_adjust(left=.09, right=.97, top=.887, bottom=.062, hspace=.63, wspace=.24)
    fig.text(.09, .957, "Pulse and false-positive checks", weight="bold", fontsize=18)
    fig.text(.09, .927, "The top row shows locally detrended flux and the tested pulse widths. The middle row shows quarter-normalized flux.",
             color=GRAY, fontsize=10.5)
    events = indexed("events")
    periods = {r["clock"]: r for r in load("periodic")}
    for a in ax.flat[:4]:
        a.set_axisbelow(True)
        a.grid(axis="y", color="#e8edf2")
        a.set_ylabel("Relative flux (ppm)")
    a = ax[0, 0]
    r = events["2161250-8-n+1"]
    c, w = float(r["bkjd"]), float(r["days"])
    t, p, s, _, _ = cached(2161250)
    a.axvspan(-w/2, w/2, color=TEAL, alpha=.09)
    trace(a, t, s, c, w, "SAP", ORANGE)
    trace(a, t, p, c, w, "PDCSAP", NAVY)
    a.set_title("KIC 2161250   ·   Q8 recovery", loc="left")
    a.set_xlabel(f"Days from BKJD {c:.3f}")
    a.legend(loc="upper right", fontsize=8)
    a = ax[0, 1]
    r = periods["7190639-P1"]
    w = float(r["shape_duration"])
    a.axvspan(-w/2, w/2, color=TEAL, alpha=.09)
    t, p, *_ = cached(7190639)
    v = [r for r in load("cycles") if r["clock"] == "7190639-P1"]
    for z, col in zip(v, (NAVY, TEAL, ORANGE)):
        trace(a, t, p, float(z["bkjd"]), w, "Q"+z["section"], col, 39)
    a.set_title("KIC 7190639   ·   three visits", loc="left")
    a.set_xlabel(f"Days from a {float(r['period']):.3f} d ephemeris")
    a.legend(loc="upper right", fontsize=8)
    for a, k, section, xlim, title, ids in (
        (ax[1, 0], 9654385, 6, (582, 617), "KIC 9654385   ·   two possible Q6 matches",
         ["9654385-P2", "9654385-P1"]),
        (ax[1, 1], 9703584, 4, (345, 373), "KIC 9703584   ·   predicted Q4 pulse", [])):
        t, p, _, _, q = cached(k)
        m = (q == section) & (t >= xlim[0]) & (t < xlim[1])
        a.scatter(t[m], p[m], s=3, color=NAVY, alpha=.54, linewidths=0)
        a.set_title(title, loc="left")
        a.set(xlim=xlim, xlabel="BKJD (TDB)")
        if ids:
            for key, col in zip(ids, (ORANGE, TEAL)):
                z = periods[key]
                c, w = float(z["shape_center"]), float(z["shape_duration"])
                a.axvspan(c-w/2, c+w/2, color=col, alpha=.22, label=f"{float(z['period']):.1f} d")
        else:
            z = next(r for r in load("recurrence") if int(r["number"]) == k)
            c, err = float(z["predicted"]), float(z["error"])
            a.axvspan(c-err, c+err, alpha=.10, color=TEAL, label="Timing ±1σ")
            a.axhline(float(events["9703584-12-n+4"]["wide_ppm"]), ls="--", color=ORANGE, label="Q12 excess")
            a.set_ylim(top=1550)
        a.legend(loc="upper left", ncols=2, fontsize=8, frameon=True, edgecolor="none")
    a = ax[2, 0]
    alt = [v for v in load("alternate") if v["number"] == "249234732" and v["aperture"] in ("1", "")]
    for j, col in enumerate((TEAL, NAVY)):
        z = {v["method"]: float(v["z"]) for v in alt if v["test"].endswith("/"+str(j))}
        a.bar(np.arange(4)+.17*(2*j-1), [z[m] for m in ("pdc", "sap", "everest", "k2sff")],
              width=.32, color=col, label=f"Visit {j+1}")
    a.set_title("EPIC 249234732   ·   correction sensitivity", loc="left")
    a.set(xticks=range(4), xticklabels=["PDCSAP", "SAP", "EVEREST", "K2SFF"], ylabel="Fixed-window score")
    a.axhline(0, color=GRAY, lw=.7)
    a.legend()
    a = ax[2, 1]
    r = events["246043087-12-n+1"]
    stamp = read(contents(246043087)[0][12][0])
    _, (delta, *_) = check(stamp, float(r["bkjd"]), float(r["days"]), motion=True)
    image = np.full(stamp.keep.shape, np.nan)
    image[stamp.keep] = delta
    x, y = stamp.xy[stamp.body].T
    a.set_title("EPIC 246043087   ·   diffuse excess")
    im = a.imshow(image, vmin=0, origin="lower", interpolation="nearest", cmap="viridis")
    a.scatter(x, y, color="white", marker="s", edgecolor=NAVY, s=16, lw=.4)
    a.set(xticks=[], yticks=[])
    a.set_xlabel("White squares mark the aperture")
    fig.colorbar(im, ax=a, label="Excess per pixel (ppm)", pad=.04)
    fig.savefig(OUT/"signals.png", dpi=175)
    plt.close(fig)


def k2():
    from astropy.io import fits
    from astropy.wcs import WCS
    from slb.pixels import product

    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.9))
    fig.subplots_adjust(left=.078, right=.98, top=.75, bottom=.16, wspace=.24)
    fig.text(.078, .918, "Two K2 repeat tests", weight="bold", fontsize=17)
    fig.text(.078, .86, "The moving source crosses the target in one visit. "
             "The second system would require a large velocity variation.", color=GRAY, fontsize=10.5)
    key = "246420312-P1/0"
    tr = next(r for r in load("tracks") if r["event"] == key and r["shift"] == "0")
    jpl = indexed("movers")[key]
    with fits.open(product(contents(246420312)[0][12][0])) as hd:
        matrix = WCS(hd[2].header, naxis=2).pixel_scale_matrix*3600
    rows = [r for r in load("track_points") if r["event"] == key and r["shift"] == "0" and float(r["z"]) >= 8]
    t = np.array([float(r["hours"]) for r in rows])
    xy = np.array([[float(r[d])-float(r["point_"+d])-float(tr["target_"+d]) for d in "xy"] for r in rows])
    sky = xy@matrix.T
    grid = np.linspace(-6., 6., 101)
    a.set_title("EPIC 246420312   ·   C12, first visit", loc="left")
    a.axhline(0, color="#ccd6e0", lw=1)
    for j, (name, col, shape) in enumerate((("east", NAVY, "o"), ("north", TEAL, "^"))):
        pred = float(jpl[name])+float(jpl[name+"_rate"])*grid
        a.plot(grid, pred, c=col, alpha=.82, lw=1.4, label="JPL "+name)
        a.scatter(t, sky[:, j], c=col, s=30, marker=shape, edgecolor="white", lw=.55,
                  label="K2 "+name, zorder=3)
    a.set(xlim=(-6.5, 6.5), ylim=(-30, 34), xlabel="Hours from pulse center", ylabel="Offset from target (arcsec)")
    a.legend(loc="upper left", ncols=2, fontsize=8.8)
    a.text(.97, .04, "223129 (2002 VD67)", transform=a.transAxes, ha="right", fontsize=9.5)

    key = "249234732-P1"
    b.set_title("EPIC 249234732   ·   Gaia Ca II spectra", loc="left")
    fit = next(v for v in load("spectra") if v["event"] == key and v["strict"] == "False")
    b.axhline(0, color="#ccd6e0", lw=1)
    b.axvline(0, color="#ccd6e0", lw=1)
    for flag, col, ls, label in (("False", NAVY, "-", "Baseline mask"), ("True", TEAL, "--", "Strict mask")):
        x, y = np.array([(float(r["K"]), float(r["log_relative"])) for r in load("velocity_grid")
                         if r["event"] == key and r["strict"] == flag]).T
        b.plot(x, y, label=label, color=col, ls=ls, lw=1.9)
    p = float(fit["dark_K"])
    b.axvline(p, c=ORANGE, ls=":", lw=1.6, label=f"Predicted +{p:.1f} km/s")
    b.scatter(p, float(fit["log_pred_constant"]), c=ORANGE, s=36, zorder=4)
    b.set(xlim=(-45, 61), ylim=(-36, 3), xlabel="Signed RV semi-amplitude (km/s)",
          ylabel="Log likelihood relative to constant RV")
    b.legend(loc="lower left", fontsize=9)
    fig.savefig(OUT/"k2.png", dpi=175)
    plt.close(fig)


def sky_motion():
    tests = load("short_tracks")
    catalog = {r["event"]:r for r in load("movers") if r["kind"] == "a"}
    cases = [("201184294-102-n+1", "11328 Mariotozzi", 10),
             ("211631458-18-n+1", "1280 Baillauda", 23),
             ("246420312-P1/0", "223129 (2002 VD67)", 10),
             ("201449820-102-m+1", "No matching track", 10)]
    fig, axes = plt.subplots(1, 4, figsize=(12.4, 4.4))
    fig.subplots_adjust(left=.06, right=.987, top=.72, bottom=.19, wspace=.26)
    fig.text(.06,.912,"Does the source move during the pulse?", fontsize=16, weight="bold")
    fig.text(.06,.848,"Positions relative to the target in six K2 exposures. The second panel covers a wider field.", color=GRAY)
    for ax, (key, label, extent) in zip(axes, cases):
        points = [r for r in tests if r["event"] == key and r["inside"] == "True" and float(r["peak"]) > 5]
        assert len(points) == 6
        d = catalog[key]
        times = np.array([float(r["hours"]) for r in points])
        ax.set_title("EPIC "+d["number"], loc="left", fontsize=10.5, pad=20)
        ax.text(0, 1.045, label, transform=ax.transAxes, color=GRAY, fontsize=9.5)
        ax.set(xlim=(-extent,extent), ylim=(-extent,extent), aspect="equal")
        ax.grid(color="#e7edf1", linewidth=.7)
        ax.tick_params(labelsize=8)
        xy = np.array([[float(r["east"]), float(r["north"])] for r in points])
        ax.plot(*xy.T, "o-", color=TEAL, label="Measured centroid", lw=1.3, ms=4, zorder=3)
        if key != "201449820-102-m+1":
            assert float(d["arcsec"]) < extent
            predicted = [float(d[k])+times*float(d[k+"_rate"]) for k in ("east","north")]
            ax.plot(*predicted, "o--", color=ORANGE, mfc="none", label="JPL prediction", lw=1., ms=7, zorder=4)
        ax.plot(0,0,"+",color=NAVY,ms=10,mew=1.6,label="Target",zorder=5)
    axes[0].set_ylabel("North (arcsec)")
    fig.text(.06,.053,"East (arcsec)",color=GRAY)
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=3, loc="lower center", bbox_to_anchor=(.56,.009))
    fig.savefig(OUT/"sky_motion.png", dpi=160)
    plt.close(fig)


def inverted():
    from scipy.stats import binned_statistic
    from unittest.mock import patch
    from . import inversion, search
    fig, ((a, b), axes) = plt.subplots(2, 2, figsize=(11.7, 8.0))
    fig.subplots_adjust(left=.086, right=.978, top=.83, bottom=.123, hspace=.47, wspace=.24)
    fig.text(.086, .943, "Brightenings in the inverted DR25 sample", weight="bold", fontsize=17)
    fig.text(.086, .902, "Both targets have a repeating peak. The velocity expected for a circular dark companion "
             "distinguishes them.", color=GRAY, fontsize=10.5)
    r = next(r for r in load("invpc_records") if r["number"] == "10782875")
    with patch.object(search, "WORK", search.WORK/"invpc"):
        t, p, s, _, q = cached(9632829)
        _, x, test, pulse, wave = inversion.tides(r)
    traces = []
    for v in load("invpc_cycles"):
        if v["clock"] == "9632829-F2":
            dx = t-float(v["bkjd"])
            use = (q == int(v["section"])) & (abs(dx) < .63)
            u = dx[use]
            base = abs(u) > .15
            def residual(y):
                return y-np.polyval(np.polyfit(u[base], y[base], 2), u)
            traces.append(np.stack([u*24, residual(p[use]), residual(s[use])]))
    u, p, s = np.hstack(traces)
    a.set_title("KIC 9632829   ·   20.7666 d", loc="left")
    for y, label, color in ((s,"SAP",ORANGE), (p,"PDCSAP",NAVY)):
        y, edges, _ = binned_statistic(u, y, bins=36, range=(-9,9), statistic="mean")
        a.plot(.5*(edges[1:]+edges[:-1]), y, label=label, color=color, lw=1.6)
    a.set(xlabel="Hours from predicted pulse", ylabel="Detrended flux (ppm)", xlim=(-9,9))
    b.set_title("KIC 10782875   ·   81.5843 d", loc="left")
    b.scatter(x, test, color=GRAY, s=14, label="Q9–17")
    b.plot(x, pulse, color=ORANGE, label="Pulse")
    b.plot(x, wave, color=TEAL, label="Tide")
    b.set(xlim=(-8,8), xlabel="Days from inverted event", ylabel="PDCSAP (ppm)")
    for ax in (a,b):
        ax.legend(loc="upper left", fontsize=9)
    for ax, k, lim in zip(axes, ("9632829", "10782875"), ((-100,100), (-15,27))):
        z = next(r for r in load("invpc_spectra") if r["number"] == k and r["strict"] == "False")
        ax.set_title(f"Ca II   ·   {z['visits']} spectra", loc="left")
        ax.axhline(0, color="#ccd6e0")
        for flag, col, desc in (("False", NAVY, "Baseline"), ("True", TEAL, "Strict")):
            curve = [r for r in load("invpc_velocity_grid") if r["event"] == z["event"] and r["strict"] == flag]
            ax.plot([float(r["K"]) for r in curve], [float(r["log_relative"]) for r in curve], color=col, label=desc)
        ax.axvline(float(z["dark_K"]), ls="--", color=ORANGE, label="From astrometry")
        ax.set(xlim=lim, xlabel="Signed velocity amplitude (km/s)", ylabel="Log likelihood relative to K = 0")
        if ax is axes[1]:
            ax.set_ylim(-50,5)
        ax.legend(loc="upper left" if ax is axes[0] else "lower left", fontsize=9)
    fig.text(.086, .025, "The pulse and tide curves at right were fitted to Q0–8. Each lower panel fixes the "
             "period and phase to the corresponding inverted event.", color=GRAY, fontsize=9.1)
    fig.savefig(OUT/"inverted.png", dpi=155)
    plt.close(fig)


def mass():
    profiles = defaultdict(list)
    for r in load("invpc_mass"):
        profiles[r["test"], r["model"]].append(r)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 5.0), sharey=True)
    fig.subplots_adjust(left=.084, right=.98, bottom=.313, top=.765, wspace=.115)
    fig.text(.084, .91, "KIC 9632829   ·   Companion mass for a circular 20.77 d orbit", weight="bold", fontsize=16)

    def draw(ax, group, key, label, color, ls="-", ref=None):
        x = [float(t["mass"]) for t in group]
        y = np.array([float(t[key]) for t in group])
        y -= y.max() if ref is None else ref
        ax.plot(x, y, label=label, color=color, ls=ls, lw=1.9)
        ax.scatter(x[y.argmax()], y.max(), color=color, s=22)

    a.set_title("Adding the Gaia measurements", loc="left")
    wd = profiles["fine", "cold_wd"]
    draw(a, wd, "flux_best", "Kepler, cold WD", ORANGE)
    draw(a, wd, "total", "Joint, cold WD", NAVY)
    draw(a, profiles["fine", "point"], "total", "Joint, point lens", TEAL, "--",
         max(float(v["total"]) for v in wd))
    a.set_ylabel("Relative log likelihood")
    b.set_title("Changing the primary radius   ·   point lens", loc="left")
    for key, color in (("smaller", ORANGE), ("standard", NAVY), ("larger", TEAL)):
        group = profiles[key, "point"]
        draw(b, group, "total", f'{float(group[0]["radius"]):.2f} solar radii', color)
    for ax in (a, b):
        ax.set(xlabel="Companion mass (solar masses)", xlim=(.6, 1.95), ylim=(-12, 1))
        ax.legend(loc="upper center", bbox_to_anchor=(.5, -.25), ncol=3, fontsize=8.6, columnspacing=1.3)
    fig.text(.084, .042, "The two joint curves at left share one zero. Other curves peak at zero. "
             "Dots mark grid maxima. The cold WD grid ends at 1.4 solar masses.", color=GRAY, fontsize=9)
    fig.savefig(OUT/"mass.png", dpi=155)
    plt.close(fig)


def lens():
    from astropy.time import Time
    from matplotlib.patches import Circle
    from joint import figures as jf
    from .lens import KIC, configure, inputs, model
    configure()
    jf.OUT = OUT
    m, q, z, x, data = jf.get(KIC)
    fig = plt.figure(figsize=(12., 11.3))
    grid = fig.add_gridspec(3, 2, left=.082, right=.965, bottom=.074, top=.888, hspace=.51, wspace=.26)
    fig.text(.082, .958, "KIC 2161250   ·   One observed pulse", weight="bold", fontsize=18)
    fig.text(.082, .928, "The fit assumes a white dwarf. Bands show the central 68% of the model draws. "
             "The predicted velocity change offers a test.", color=GRAY, fontsize=10.4)
    a = fig.add_subplot(grid[0, 0])
    f = m.phot
    h = model.predict(x, f[:, 0], 1)[0].sum(axis=1)
    base, _ = jf.baseline(f, x, h)
    center = next(float(row["p50"]) for row in load("lens_posterior") if row["parameter"] == "front_bkjd")
    a.scatter(f[:, 0]-center, (f[:, 1]-base)/(1.+base*1e-6), s=12, lw=0, color=NAVY, alpha=.64)
    t = np.linspace(-1.35, 1.35, 481)
    curves = model.predict(q[::12], t+center, 1)
    jf.band(a, t, curves.sum(axis=2), ORANGE, "Net pulse")
    a.plot(t, np.median(curves[:, :, 1], axis=0), color=TEAL, ls="--", lw=1.4, label="WD transit")
    a.set(xlim=t[[0, -1]], xlabel=f"Days from BKJD {center:.5f}", ylabel="Detrended flux (ppm)")
    a.text(.98, .94, f"Center {1440*(center-797.478):.2f} min after SkyDex", transform=a.transAxes,
           ha="right", va="top", color=GRAY, fontsize=8.9)
    a.set_title("Kepler Q8   ·   237 exposures in the fit", loc="left")
    a.legend(loc="upper left")

    a = fig.add_subplot(grid[0, 1])
    with np.load(inputs.WORK/f"{KIC}_8_field.npz") as v:
        stars = (v["positions"]-v["positions"][0])@v["J"].T
    with np.load(inputs.WORK/f"{KIC}_8_field_aligned.npz") as v:
        sky, mocks = v["obs"][:2], v["mocks"][:, :2]
    bias = np.median(mocks, axis=0)
    radius = np.percentile(np.linalg.norm(mocks-bias, axis=1), 95)
    a.scatter(*mocks.T, s=5, c=TEAL, alpha=.18, lw=0)
    a.add_patch(Circle(bias, radius, fill=False, color=TEAL, ls="--", label="95% of injections"))
    a.scatter(0, 0, color=NAVY, marker="+", s=80, lw=1.5, label="Target")
    a.scatter(*stars[1:].T, marker="o", edgecolor=NAVY, facecolor="none", label="Neighbor")
    a.scatter(*sky, color=ORANGE, marker="D", s=40, lw=.7, edgecolor="white", label="Pulse")
    a.set(aspect="equal", xlim=(-1.45, 1.45), ylim=(-1.25, 1.25), xlabel="East (arcsec)", ylabel="North (arcsec)")
    a.set_title("Q8 source position", loc="left")
    a.legend(loc="center left", bbox_to_anchor=(1., .53))

    a = fig.add_subplot(grid[1, 0])
    jf.compare(a, data)
    a.set_title(f"Gaia DR4   ·   {len(data[0])} transit means", loc="left")
    a.set_xlabel("Modeled along-scan displacement (mas)")
    a.set_ylabel("Observed displacement (mas)")

    a = fig.add_subplot(grid[1, 1])
    ticks = ["2027-05", "2027-09", "2028-01", "2028-05", "2028-09", "2029-01", "2029-05"]
    tick = Time([s+"-01" for s in ticks], scale="tdb").jd-2454833.
    time = np.linspace(tick[0], tick[-1], 330)
    v = model.predict(q[::5], time)
    jf.band(a, time, v-v[:, :1], TEAL)
    a.axhline(0, color=GRAY, lw=.7)
    a.set(xticks=tick, xticklabels=ticks, xlim=time[[0, -1]], xlabel="Date (TDB)", ylabel="RV change (km/s)")
    a.set_title("Prediction relative to 1 May 2027", loc="left")

    a = fig.add_subplot(grid[2, 0])
    b = fig.add_subplot(grid[2, 1])
    jf.rear_panel((a, b), KIC, q, z)
    a.tick_params(labelbottom=True)
    a.set_xlabel("Rear conjunction (BKJD)")
    a.set_title("Timing depends on the eclipse model", loc="left")
    b.set_title("Many trial times   ·   no secure eclipse", loc="left")
    for v in (a, b):
        v.axvline(1324.10, color=ORANGE, ls="--", lw=1.)
    fig.text(.082, .017, "The dashed lines mark BKJD 1324.10. The local dip was selected after searching the light curve. "
             "Both eclipse panels use PDCSAP.", color=GRAY, fontsize=9.1)
    fig.savefig(OUT/"lens.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    paths()
    phases()
    recovery()
    signals()
    k2()
    sky_motion()
    inverted()
    mass()
    lens()

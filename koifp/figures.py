"""Render diagnostics directly from the selected windows and image measurements."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from slb import pixels, scene
from slb.archive import rows, RESULTS
from slb.visits import Visits
from .audit import KIC, SID, D, EPOCH
from .compare import folded
from .heartbeat import check
from .inputs import OUT
from .light import curve
from .morph import window

BLUE = "#14658a"
TEAL = "#078576"
RED = "#b5452f"
INK = "#192f43"
plt.rcParams.update({"axes.spines.right":False, "axes.spines.top":False,
    "axes.edgecolor":"#b4c4ce", "axes.titleweight":"bold", "axes.titlepad":10,
    "axes.titlelocation":"left", "axes.titlesize":12, "font.size":10, "text.color":INK,
    "axes.labelcolor":INK, "xtick.color":INK, "ytick.color":INK, "legend.frameon":False})


def finish(fig, name, title):
    fig.suptitle(title, x=.025, ha="left", fontsize=16, fontweight="bold")
    fig.savefig(OUT/(name+".png"), dpi=165, bbox_inches="tight", pad_inches=.15)
    plt.close(fig)


def subtract(t, p, c, d):
    x = (t-c)/d
    use = (abs(x)<2.5) & (abs(x)>.58)
    for _ in range(3):
        y = p-np.polyval(np.polyfit(x[use], p[use], 2), x)
        use &= abs(y)<4*1.4826*np.median(abs(y[use]-np.median(y[use])))
    return y


def recovery():
    fig, ax = plt.subplots(2, 2, figsize=(12, 7.3), layout="constrained")
    fig.get_layout_engine().set(wspace=.07, hspace=.09)
    t,p,s,n,q = curve(KIC)
    sl = abs(t-EPOCH)<3*D
    t,p,s = (a[sl] for a in (t,p,s))
    a = ax[0,0]
    a.axvspan(-D/2,D/2,color=TEAL,alpha=.09)
    for y,color,label,offset in ((p,BLUE,"PDCSAP",0), (s,TEAL,"SAP", -3500)):
        a.axhline(offset, color="#aabccc", lw=1)
        a.scatter(t-EPOCH, subtract(t,y,EPOCH,D)+offset, s=10, color=color, alpha=.78, linewidths=0)
        a.text(-1.8, offset+1700, label, color=color, weight="bold")
    a.set(title="A    The same rise in both reductions", xlim=(-1.9,1.9), ylim=(-5400,3400),
          yticks=[-3500,-1500,0,2000], yticklabels=["0","2,000","0","2,000"],
          xlabel="Days from BKJD 797.478", ylabel="Local excess (ppm)   ·   SAP shifted")

    a = ax[0,1]
    z = [r for r in rows(OUT/"q8_grid.csv") if r["grid_width"]=="True"]
    x = np.arange(len(z))
    for label,key,color in [("Local S/N","local_snr",BLUE),("Quarter-scaled score","z",RED)]:
        y = [float(r[key]) for r in z]
        a.plot(x,y,"o-",lw=2,ms=5,color=color,label=label)
        a.text(x[-1]+.1,y[-1],f"{y[-1]:.2f}",va="center",color=color,weight="bold")
    a.axhline(5,ls="--",lw=1.1,c=INK,label="Original cut at 5")
    a.set(title="B    Q8 scatter reduces the score", xlabel="Original template duration (hours)",
          xticks=x, xticklabels=[f"{24*float(r['width']):g}" for r in z],
          ylabel="Score",xlim=(-.2,5.85),ylim=(0,19.7))
    a.legend(loc="upper left",fontsize=9)

    a = ax[1,0]
    v = Visits(KIC)
    f = v.info[8][0]
    stamp = pixels.read(f,cadence=v.curves[8]["cadence"])
    prf,wcs,_ = scene.detector(f,stamp,"linear")
    xy,light = scene.field(SID,wcs,EPOCH)
    _,positions,_,_ = scene.scene(stamp,EPOCH,D,prf,xy,light)
    _,(delta,*_) = pixels.check(stamp,EPOCH,D,True,trials=401)
    r = next(x for x in rows(RESULTS/str(KIC)/"scene.csv") if x["mode"]=="linear" and x["corrected"]=="True")
    target = positions[0]
    inset = a.inset_axes([.59,.17,.40,.68])
    image = np.full(stamp.keep.shape, np.nan)
    image[stamp.keep] = delta
    a.imshow(image, origin="lower", cmap="Blues", interpolation="nearest", aspect="equal")
    a.set_xlim(-.5, image.shape[1]*1.84-.5)
    a.set_xticks(np.arange(image.shape[1]))
    a.set_yticks(np.arange(image.shape[0]))
    a.set(title="C    Motion-corrected difference image",xlabel="Pixel column",ylabel="Pixel row")
    a.scatter(*target, marker="+", s=135, lw=1.6,color="white")
    inset.add_patch(Circle((0,0),float(r["injection_95"]),ec=BLUE,fc="#e5f1f6",ls="--"))
    use = np.linalg.norm(positions-target,axis=1).argsort()[1]
    inset.scatter(*(positions[use]-target),marker="x",color="#897142",s=45)
    inset.scatter(0,0,marker="+",color=INK,s=90,lw=1.8)
    inset.scatter(float(r["offset_x"]),float(r["offset_y"]),s=35,color=RED)
    inset.set(xlim=(-.32,.32),ylim=(-.32,.32),xticks=[],yticks=[],aspect="equal")
    inset.set_title(f"Offset   {float(r['offset']):.3f} px", fontsize=9,loc="center",pad=4)
    inset.set_xlabel(f"95% radius   {float(r['injection_95']):.3f} px", fontsize=9)
    for spine in inset.spines.values():
        spine.set_visible(True)

    a = ax[1,1]
    trials = list(rows(OUT/"injections.csv"))
    qs = np.arange(4,18)
    for key,label,color,dx in [("old_pass","Original score ≥ 5",BLUE,-.19),("new_resolved","New first pass",TEAL,.19)]:
        counts = [sum(r[key]=="True" for r in trials if int(r["quarter"])==j) for j in qs]
        a.bar(qs+dx, counts, .36, label=label, color=color)
    a.axvspan(7.5,8.5, color=RED,alpha=.12,zorder=0)
    a.text(7.81,4.5,"3",va="bottom",ha="center",color=RED,weight="bold")
    a.set(title="D    Recovery of 48 injected pulses per quarter", xlabel="Kepler quarter",
          ylabel="First-pass detections",xticks=qs,xlim=(3.3,17.7),ylim=(0,59),yticks=[0,12,24,36,48])
    a.legend(loc="upper left", fontsize=9, ncol=2)
    finish(fig, "recovery", "KIC 2161250    /    Why the Q8 pulse fell below the search threshold")


def signals():
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 6.4), layout="constrained")
    fig.get_layout_engine().set(wspace=.06, hspace=.08)
    for ax,k,title,color in zip(axs.flat, [7190639,3342467,12254688,9632829],
        ["KOI-6157.01 host", "KOI-3278", "Historical FP host", "External comparison"],
        [TEAL,BLUE,BLUE,TEAL]):
        r = next(x for x in rows(OUT/"periodic.csv") if int(x["kic"])==k and x["name"])
        c,P,d = (float(r[key]) for key in ("shape_center","period","shape_duration"))
        x,y,s = window(curve(k), c, d, P)
        use = abs(x)>.64
        for v,clr,marker,label in ((s,"#a8b7c6","o","SAP"),(y,color,".","PDCSAP")):
            residual = v-np.polyval(np.polyfit(x[use],v[use],2), x)
            ax.plot(x*d*24, residual, marker, lw=0, ms=3.6, alpha=.85, color=clr, label=label)
        ax.axhline(0,c="#a9bac8",lw=.8)
        ax.axvspan(-d*12,d*12,color=color,alpha=.07)
        ax.set(title=f"KIC {k}   ·   {title}", xlabel="Hours from the pulse", ylabel="Excess (ppm)")
        ax.text(.04,.92,f"{P:.4f} d",transform=ax.transAxes,va="top",weight="bold",color=color)
        ax.margins(y=.22)
        if k==7190639:
            ax.legend(fontsize=8,loc="upper right",handletextpad=.2)
    finish(fig,"signals","Kepler brightening search    /    Recovered signals")


def pitfalls():
    fig, axes = plt.subplots(2,2,figsize=(11.5,6.7),layout="constrained")
    fig.get_layout_engine().set(wspace=.06,hspace=.08)
    for ax,k in zip(axes[0], (4634135,9328641)):
        for r in rows(OUT/"baseline.csv"):
            if int(r["kic"])!=k:
                continue
            P,c,d,h = (float(r[z]) for z in ("period","center","duration","half"))
            _,x,y = folded(k,P,c,d,h)
            if h==2.7:
                continue
            ax.plot(x,y,color=BLUE if h>3 else RED, lw=1.8,label=f"±{h:.1f} d baseline")
        ax.axvspan(-.5*d,.5*d,color=TEAL,alpha=.14)
        ax.axhline(0,c=INK,lw=.6)
        ax.set(title=f"KIC {k}   ·   {P:.3f} d",xlim=(-2.5,3.1),xlabel="Days from proposed rise",
               ylabel="Median residual (ppm)")
        ax.legend(fontsize=9,loc="lower right" if k==4634135 else "lower left")
    ax=axes[1,0]
    _,p,_,n,q=curve(10989274)
    _,p2,_,n2,_=curve(9851142)
    _,i,j=np.intersect1d(n,n2,return_indices=True)
    use=q[i]==10
    ax.scatter(p2[j[use]]/1e4,p[i[use]]/1e4,s=8,color=TEAL,alpha=.6)
    ax.set(title="KIC 10989274   ·   Inverted binary signal",xlabel="KIC 9851142 flux change (%)",
           ylabel="KIC 10989274 flux change (%)")
    ax.text(.96,.91,"Q10    r = −0.981",transform=ax.transAxes,ha="right",weight="bold")
    ax=axes[1,1]
    z=[r for r in rows(OUT/"repeats.csv") if r["kic"]=="10389280"]
    ax.errorbar([int(r["quarter"]) for r in z],[float(r["amp"]) for r in z],
                [float(r["err"]) for r in z],fmt="o", color=BLUE,capsize=4)
    ax.axhline(0,c=INK,lw=.6)
    ax.set(title="KIC 10389280   ·   One event drives the fold",xticks=[4,8,12,16], xlim=(2.8,17.2),
           xlabel="Quarter at the 358.804 d prediction",ylabel="PDCSAP excess (ppm)")
    finish(fig,"pitfalls","False-positive checks    /    Dips, contamination and isolated events")


def tides():
    fig, axes = plt.subplots(2,2,figsize=(11.7,6.7),layout="constrained")
    fig.get_layout_engine().set(wspace=.06,hspace=.08)
    for j,k in enumerate((8381693,7622059)):
        r,x,y,box,tide,u,rv,err,pre = check(k)
        ax = axes[0,j]
        ax.scatter(x,y,s=10,c=INK,zorder=4,label="Q9–17")
        ax.plot(x,box,lw=1.7,c=RED,label="Pulse")
        ax.plot(x,tide,lw=2,c=TEAL,label="Tides + velocity")
        ax.set(title=f"KIC {k}   ·   {r['period']:.4f} d",xlim=(-.5,.5),
               ylabel="PDCSAP (ppm)")
        ax.legend(fontsize=8,loc="upper left")
        ax.margins(y=.12)
        ax=axes[1,j]
        ax.errorbar(u,rv,yerr=err,fmt="o",ms=4,color=BLUE,elinewidth=1,capsize=2)
        ax.plot(x,pre,lw=2,c=TEAL)
        ax.set(title=f"Gaia DR4   ·   {len(rv)} velocities",xlim=(-.5,.5),
               xlabel="Orbital phase relative to the rise",ylabel="Radial velocity (km/s)")
    finish(fig,"tides","Broad brightenings    /    Predicting later quarters from Q0–8")


if __name__ == "__main__":
    recovery()
    signals()
    pitfalls()
    tides()

"""Reproducible figures from derived tables and the original cadence data."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .archive import RESULTS,CONTROLS,rows
from .visits import Visits
from .pulse import fast
from .pixels import shape

OUT = RESULTS/"pilot"
INK,BLUE,TEAL,RED,MUTED = "#162E42","#2461A2","#037B6C","#BC4831","#597287"
plt.rcParams.update({"font.size":9,"font.family":"DejaVu Sans","axes.spines.top":False,
  "axes.spines.right":False,"axes.edgecolor":"#AAC0CC","axes.labelcolor":INK,
  "axes.titlecolor":INK,"text.color":INK,"ytick.color":MUTED,"xtick.color":MUTED,
  "axes.titlelocation":"left","axes.titleweight":"bold","axes.titlesize":11,"pdf.fonttype":42})


def finish(fig,dest):
    fig.savefig(dest,bbox_inches="tight",dpi=170,metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


def local(star,s,c,w):
    d = star.curves[s]
    t,y = d["time"],d["pdc"]
    r = fast.fit_pulse(t,y,c,w,bin_days=star.info[s][0]["cadence_days"])
    if r is None:
        return
    m = abs(t-c)<1.55*w
    x = t[m]-c
    val = (y[m]-np.polynomial.polynomial.polyval(x/r["half_window"],r["baseline"]))*1.e6
    return x,val,r["amplitude_ppm"]


def pilot():
    f,axes = plt.subplots(5,2,figsize=(10,10),gridspec_kw={"width_ratios":[1.05,1.6]})
    f.subplots_adjust(hspace=.56,wspace=.28,top=.856,bottom=.1)
    f.text(.125,.962,"Known Kepler pulses",fontsize=20,fontweight="bold")
    f.text(.125,.93,"5 of 5 systems recovered     /     10 of 21 eligible centers matched     /     2 systems with ≥2 eligible matches",color=TEAL,fontsize=10)
    f.text(.125,.902,"Strongest blind match in each system",weight="bold")
    f.text(axes[0,1].get_position().x0,.902,"All predicted pulse windows",weight="bold")
    names = ("KOI-3278","SLB1","SLB2","SLB3","Diluted SLB")
    windows = list(rows(OUT/"windows.csv"))
    peaks = {p["event"]:p for p in rows(OUT/"peaks.csv")}
    for n,name,(a,b) in zip(CONTROLS,names,axes):
        ref = [r for r in windows if int(r["number"])==n and r["sign"]=="1"]
        best = max((r for r in ref if r["event"]),key=lambda q:float(q["z"]))
        v = peaks[best["event"]]
        c,w = float(v["bkjd"]),float(v["duration_days"])
        x,y,h = local(Visits(n),int(best["section"]),c,w)
        a.scatter(x*24,y,s=6,c=MUTED,alpha=.75,lw=0)
        grid = np.linspace(-1.55*w,1.55*w,501)
        a.plot(grid*24,h*shape(grid,0,w),c=TEAL,lw=1.6)
        a.set_ylabel("PDCSAP  (ppm)")
        a.set_title(f"{name}   ·   KIC {n}   ·   Q{best['section']}",fontsize=10)
        for r in ref:
            t = float(r["expected_bkjd"])
            if r["eligible"]=="True":
                if r["matched"]=="True":
                    b.scatter(t,float(r["z"]),s=28,color=TEAL,zorder=3)
                else:
                    b.scatter(t,float(r["forced_z"]),s=24,facecolor="white",edgecolor=BLUE,zorder=3)
            else:
                b.scatter(t,0,s=24,marker="x",color=RED,zorder=3)
        b.axhline(5,color=MUTED,ls="--",lw=.8)
        b.set_ylim(-1.5,max(9,float(best["z"])*1.16))
        b.set_xlim(100,1620)
        b.set_ylabel("Local score")
        b.grid(axis="x",lw=.45,color="#CFDDE2")
        if n==3835482:
            b.annotate("Shifted peak at +11.3 h",(1274.9,0),xytext=(860,16),
                       arrowprops=dict(color=RED,arrowstyle="->"),color=RED,fontsize=8)
        if n!=8145411:
            b.tick_params(labelbottom=False)
    a.set_xlabel("Hours from detected center")
    b.set_xlabel("BKJD  (days)")
    f.text(.125,.039,"Left   ·   Local quadratic removed. Green lines show the fitted pulse.",color=MUTED)
    f.text(.125,.017,"Right   ·   Filled dots show blind hits. Open dots show the best forced score for misses. Crosses mark ineligible centers.",color=MUTED)
    finish(f,OUT/"controls.pdf")


def sensitivity():
    f,axes = plt.subplots(1,2,figsize=(10,3.7),sharey=True)
    f.subplots_adjust(wspace=.12,top=.77,bottom=.18)
    f.text(.125,.96,"Blind recovery in the injection panel",fontsize=17,weight="bold")
    f.text(.125,.875,"120 targets per mission. Each cell shows the fraction of eligible windows with a hit, including pre-existing peaks.",color=MUTED)
    for a,m in zip(axes,("Kepler","K2")):
        series = [r for r in rows(RESULTS/"injections.csv") if r["mission"]==m and r["cycles"]=="all"]
        heights = sorted({int(r["ppm"]) for r in series})
        widths = sorted({float(r["width"]) for r in series})
        data = np.array([[next(int(q["found"])/int(q["eligible"]) for q in series
                 if float(q["width"])==w and int(q["ppm"])==h) for h in heights] for w in widths])
        a.imshow(data,cmap="GnBu",vmin=0.,vmax=1.,aspect="auto")
        for (i,j),v in np.ndenumerate(data):
            a.text(j,i,f"{v:.0%}",ha="center",va="center",color="white" if v>.7 else INK)
        a.set_xticks(range(len(heights)),heights)
        a.set_yticks(range(len(widths)),widths)
        a.set_title(m)
        a.set_xlabel("Injected peak  (ppm)")
    axes[0].set_ylabel("Duration  (days)")
    finish(f,RESULTS/"injections.pdf")


if __name__=="__main__":
    pilot()
    sensitivity()

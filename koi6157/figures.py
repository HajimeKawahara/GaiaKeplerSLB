"""Show the 98 d signal, its selection and the distinct 611 d detection."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle
from slb.archive import rows
from .data import S, C, FIRST, OUT, WORK, box

INK, BLUE, RUST, FAINT = "#193249", "#08786f", "#b24424", "#cad6dc"
plt.rcParams.update({"font.size":10, "axes.titlesize":12, "axes.labelcolor":INK,
                     "text.color":INK, "xtick.color":INK, "ytick.color":INK,
                     "axes.spines.top":False,"axes.spines.right":False,
                     "axes.edgecolor":FAINT, "axes.titleweight":"bold","axes.titlepad":9})


def page(label, title, note):
    f = plt.figure(figsize=(12,8.3))
    f.text(.075,.947,label,weight="bold",color=BLUE,fontsize=11)
    f.text(.075,.893,title,fontsize=20,weight="bold")
    f.text(.075,.068,note,fontsize=10,linespacing=1.5,va="top")
    return f


def dip():
    f = page("KIC 7190639    /    KEPLER    /    01", "KOI-6157.01  ·  a shallow dip at 98.1020983 days",
             "The period and phase came from these data. In 60,231 of 262,144 quarter sign patterns, a search at two durations found a peak\n"
             "at least as strong as the tuned signal. This conditional comparison assumes independent, sign-symmetric quarter residuals.")
    g = f.add_gridspec(2,2,left=.075,right=.96,bottom=.16,top=.81,wspace=.25,hspace=.55)
    ax = f.add_subplot(g[0,0])
    n,x,y,k = np.load(WORK/"fold.npy").T
    ax.scatter(24*x,y,s=9,color=FAINT)
    seq = k-4801*n
    bins = [seq==i for i in np.unique(seq)]
    mid,avg,err = np.array([(x[m].mean()*24,y[m].mean(),y[m].std(ddof=1)/np.sqrt(m.sum()))
                            for m in bins if m.sum()>5]).T
    v = np.linspace(-4,4,801)
    ax.plot(v,-153.43*box(v/24),lw=2,color=RUST,label="Integrated box")
    ax.errorbar(mid,avg,err,fmt="o",ms=4,color=INK,label="Cadence means")
    ax.set(xlim=(-4,4),ylim=(-510,510),xlabel="Hours from the catalogue centre",ylabel="Flux residual (ppm)")
    ax.set_title("A    Folded PDCSAP photometry",loc="left")
    ax.legend(ncols=2,fontsize=9,frameon=False,loc="upper right")

    ax = f.add_subplot(g[0,1])
    a = list(rows(OUT/"events.csv"))[:15]
    n,d,e = np.array([(int(r["quarter"]),float(r["depth_ppm"]),float(r["noise_ppm"]))
                      for r in a if r["depth_ppm"]]).T
    ax.axhline(0,color=FAINT)
    ax.axhspan(153.43-30.95,153.43+30.95,color=BLUE,alpha=.11)
    ax.axhline(153.43,color=BLUE,lw=1.2)
    ax.errorbar(n,d,e,fmt="o",capsize=2,color=BLUE,ms=5)
    ax.text(7,22,"gap",ha="center",color=INK,fontsize=9)
    ax.text(15.9,431,"Mean 153 ± 31 ppm",ha="right",weight="bold",color=BLUE)
    ax.set(xlim=(1.3,16.7),ylim=(-180,500),xticks=range(2,17),xlabel="Kepler quarter",ylabel="Dimming depth (ppm)")
    ax.set_title("B    Dimming in 13 of 14 usable windows",loc="left")

    ax = f.add_subplot(g[1,0])
    records = list(rows(OUT/"search.csv"))
    for h,c in ((1.225,BLUE),(1.952,"#7687af")):
        p,y = np.array([(float(r["p_d"]),float(r["max_score"])) for r in records
                        if float(r["hours"])==h and r["sign"]=="1"]).T
        ax.scatter(p,y,s=14,color=c,label=f"{h:g} h",alpha=.82)
    ax.plot(98.101,5.7224,"*",ms=14,color=RUST)
    ax.annotate("Tuned 98.101 d",(98.101,5.72),(93.8,5.99),color=RUST,
                arrowprops=dict(arrowstyle="-",color=RUST))
    ax.axhline(4.995,color=INK,lw=1,ls="--")
    ax.text(90.2,5.055,"Fixed KOI",ha="left",color=INK,bbox=dict(facecolor="white",alpha=.88,edgecolor="none"))
    ax.set(xlim=(90,106),ylim=(3.45,6.35),ylabel="Search score",xlabel="Trial period (days)")
    ax.legend(frameon=False,loc="upper left",ncols=1,fontsize=9)
    ax.set_title("C    Best other dip per 0.1 d interval",loc="left")

    ax = f.add_subplot(g[1,1])
    d = np.load(WORK/"position.npz")
    img = ax.imshow(d["score"],origin="lower",extent=(-8.1,8.1,-8.1,8.1),cmap="viridis",vmin=-2,vmax=5)
    f.colorbar(img,ax=ax,pad=.03,fraction=.05,label="Projected PRF score")
    ax.set_anchor((.6,.5))
    ax.add_patch(Circle((0,0),2.34,fill=False,ec="white",lw=1.2,ls="--"))
    ax.plot(0,0,"+",mec=INK,ms=14,mew=1.3)
    ax.plot(*d["shift"][0],"o",ms=6,mfc="none",mec=INK,mew=1.8)
    ax.text(0,-5.9,"Offset 0.63″",ha="center",weight="bold",color="white")
    ax.text(0,6.1,"95% radius 2.34″",ha="center",color="white",fontsize=9)
    ax.set(xlim=(8,-8),ylim=(-8,8),xlabel="East (arcsec)",ylabel="North (arcsec)")
    ax.set_title("D    Dimming position",loc="left")
    return f


def long_period():
    f = page("KIC 7190639    /    KEPLER    /    02", "The first Kepler detection lies beside the 611.6-day pulse",
             "The dark curve is the scaled joint pulse model. The orange curve shows the earlier Kepler dip template at its reported depth.\n"
             "The dip is 92 ± 54 ppm in the joint fit, or 0 ± 66 ppm in Q2 and Q8 alone. The proposed white dwarf remains unconfirmed.")
    g = f.add_gridspec(2,6,left=.075,right=.97,bottom=.16,top=.80,wspace=.90,hspace=.63)
    n,x,y,p,d = np.load(WORK/"wings.npy").T
    for i,q in enumerate((2,8,15)):
        ax = f.add_subplot(g[0,2*i:2*i+2])
        m = (n==i)&(abs(x)<1.55)
        ax.axhline(0,lw=1,color=FAINT)
        ax.scatter(24*x[m],y[m],s=11,color="#8bb9b5",alpha=.8)
        ax.plot(24*x[m],p[m],color=INK,lw=2)
        ax.plot(24*x[m],d[m],color=RUST,lw=2)
        pre = FIRST[0]+i*FIRST[1]-np.median(S["q"][:,1]+i*S["q"][:,0])
        ax.text(24*pre,-655,f"{24*pre:.1f} h",ha="center",color=RUST,weight="bold")
        if i==2:
            ax.axvspan(24*x[m].max(),36,color=FAINT,alpha=.38)
            ax.text(26.5,880,"gap",ha="center")
        ax.set_title(f"Q{q}",loc="left")
        ax.set(xlim=(-36,36),ylim=(-780,1320),xticks=[-24,-12,0,12,24],xlabel="Hours from pulse centre")
        if not i:
            ax.set_ylabel("Flux residual (ppm)")
    for i,q in enumerate((6,12)):
        ax = f.add_subplot(g[1,i*3:i*3+3])
        samples = S["q"][:,1]+S["q"][:,0]*i+S["z"][:,14]
        mid = np.median(samples)
        t = C[np.argmin(abs(C-mid))]
        ax.hist(samples,bins=np.arange(mid-26,mid+26.1,.5),density=True,color=BLUE,alpha=.67)
        ax.axvline(mid,color=INK,lw=1.4)
        ax.axvline(t,color=RUST,lw=2)
        ax.text(t-np.sign(t-mid)*.8,.40,f"KOI\n{t-mid:+.2f} d",ha="right" if t>mid else "left",
                va="top",color=RUST,weight="bold")
        ax.set(xlim=(mid-18,mid+18),ylim=(0,.53),xlabel="BKJD (days)",ylabel="Posterior density (1/day)")
        ax.set_title(f"Q{q}    Predicted rear conjunction",loc="left")
        ax.ticklabel_format(axis="x",useOffset=False)
    return f


if __name__=="__main__":
    with PdfPages(OUT/"koi6157.pdf",metadata={"CreationDate":None,"Title":"Kepler signals in KIC 7190639"}) as pdf:
        for name,func in (("dip",dip),("pulse",long_period)):
            fig = func()
            fig.savefig(OUT/(name+".png"),dpi=150)
            pdf.savefig(fig)
            plt.close(fig)

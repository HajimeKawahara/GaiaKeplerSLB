"""Compare the Kepler pulse, localization and predicted velocity for the two singled-out stars."""
import json
from datetime import date
import matplotlib.dates as dates
import numpy as np
from .figures import plt,finish,INK,BLUE,TEAL,RED,MUTED
from .archive import RESULTS,rows
from .lead import TARGETS,binary,Window,lb
from .pixels import read,check,CAD
from .visits import Visits


def datafile(n,file):
    return RESULTS/str(n)/file


def image(ax,stamp,value,scale,row,name):
    arr = np.full(stamp.keep.shape,np.nan)
    arr[stamp.keep] = value
    ax.set_facecolor("#F0F3F5")
    ax.imshow(arr,origin="lower",cmap="magma",vmin=-.08*scale,vmax=scale,interpolation="nearest")
    ax.scatter(float(row["target_x"]),float(row["target_y"]),s=115,marker="+",c="#68FFDB",lw=1.6)
    if name=="Pulse excess":
        ax.scatter(float(row["measured_x"]),float(row["measured_y"]),s=185,
                   facecolors="none",edgecolors="white",lw=1.1)
    ax.set_title(name,fontsize=10,pad=6)
    ax.set(xticks=[],yticks=[])


def page():
    f = plt.figure(figsize=(12,10),facecolor="white")
    f.text(.07,.95,"Kepler single pulses on Gaia orbits",weight="bold",fontsize=20)
    f.text(.07,.923,"Conditional white dwarf fits    /    One observed pulse per system    /    No confirming radial velocities",color=MUTED,fontsize=11)
    for col,(n,(s,c,_)) in enumerate(TARGETS.items()):
        off = .07+.48*col
        row = next(rows(datafile(n,"joint.csv")))
        ast = next(rows(datafile(n,"astrometry.csv")))
        q = next(rows(datafile(n,"scene.csv")))
        cfg = json.loads(datafile(n,"local_fit.json").read_text())
        x = np.array(cfg["parameters"])
        z = binary(x)
        band = row["band"]
        light = Window(n,band)
        t = light.t-x[1]
        color = TEAL if col==0 else BLUE
        delta = float(row["al_chi2"])-float(ast["chi2"])
        label = "Priority" if col==0 else "Tentative · relaxed search"
        f.text(off,.868,f"KIC {n}    ·    Q{s}    /    {label}",fontsize=13,weight="bold",color=color)
        f.text(off,.843,f"{'PDCSAP' if band=='pdc' else 'SAP'}    /    BKJD {float(row['epoch']):.4f}    /    {float(row['duration_h']):.2f} hours",fontsize=10)
        ax = f.add_axes([off,.655,.38,.164])
        factor = float(row["fraction"])
        fit = factor*lb.exposure(z,t,CAD)[0]
        residuals = light.residual(fit)*light.err
        curve = np.linspace(-.88,.88,751)
        ax.axhline(0,lw=.8,color="#D5E0E4")
        ax.scatter(t*24,(fit+residuals)/1.e3,s=12,color=INK,alpha=.68,lw=0,label="Long cadence")
        ax.plot(24*curve,factor*lb.exposure(z,curve,CAD)[0]/1.e3,lw=2.1,color=color,label="Integrated fit")
        ax.set(xlim=(-20,20),ylim=(-2.6,7.5),xticks=np.arange(-18,19,6),ylabel="Relative flux (ppt)")
        ax.tick_params(labelbottom=False)
        ax = f.add_axes([off,.593,.38,.052])
        ax.axhspan(-1.,1.,facecolor="#EDF2F4")
        ax.axhline(0.,color=MUTED,lw=.6)
        ax.scatter(t*24,residuals/light.err,s=9,lw=0,color=color)
        ax.set(xlim=(-20,20),xticks=np.arange(-18,19,6),ylim=(-3.9,3.9),yticks=[-2,0,2],
               ylabel="Res. (σ)",xlabel="Hours from fitted center")
        star = Visits(n)
        stamp = read(star.info[s][0],cadence=star.curves[s]["cadence"])
        _,(excess,*_) = check(stamp,c+x[1],float(row["width"]),trials=401)
        for j,(a,title) in enumerate([(stamp.raw,"Median field"),(excess,"Pulse excess")]):
            ax = f.add_axes([off+.162*j,.398,.146,.118])
            image(ax,stamp,a,max(a),q,title)
        f.text(off,.361,f"Offset {float(q['offset']):.3f} px    /    95% injection radius {float(q['injection_95']):.3f} px",fontsize=10)
        f.text(off,.337,f"Gaia alone    i = {float(ast['inc']):.2f}°    /    Δχ² of astrometry in joint fit = {delta:.2f}",fontsize=9.5,color=INK if delta<4 else RED)
        f.text(off,.296,f"P = {z.p:.1f} ± {float(row['period_err']):.1f} d     ·     M₂ = {z.m2:.2f} ± {float(row['secondary_err']):.2f} M☉",weight="bold",color=color,fontsize=11)
        ax = f.add_axes([off,.136,.38,.133])
        rv = list(rows(datafile(n,"rv_forecast.csv")))
        t = [date.fromisoformat(r["date_tdb"]) for r in rv]
        y,sigma = np.array([[float(r[k]) for r in rv] for k in ("rv_minus_gamma_kms","formal_kms")])
        ax.axhline(0,color=MUTED,lw=.65)
        ax.fill_between(t,y-sigma,y+sigma,color=color,alpha=.15,lw=0)
        ax.plot(t,y,color=color,lw=1.9)
        ax.set(ylim=(-12,12),xlim=(t[0],t[-1]),ylabel="RV − γ (km/s)")
        ax.xaxis.set_major_locator(dates.MonthLocator(bymonth=[1,7]))
        ax.xaxis.set_major_formatter(dates.DateFormatter("%b %Y"))
        ax.tick_params(axis="x",labelsize=8.5)
        ax.text(.03,.055,"Primary star prediction",transform=ax.transAxes,fontsize=8,color=MUTED)
    f.text(.07,.075,"Top panels show detrended flux and residuals. The crosses locate the target and the circles mark the fitted source of the excess.",fontsize=9)
    f.text(.07,.052,"The velocities and local 1σ errors assume a dark white dwarf. Systematics, competing orbits and selection effects are outside these errors.",fontsize=9,color=MUTED)
    f.savefig(RESULTS/"candidates.png",bbox_inches="tight",dpi=150)
    finish(f,RESULTS/"candidates.pdf")


def repeats():
    from .velocities import epochs,ep,measurements
    f = plt.figure(figsize=(11.8,8.4))
    f.text(.07,.95,"Three passages and the sign of the velocity",fontsize=19,weight="bold")
    f.text(.07,.916,"Fixed photometric periods    /    Kepler PDCSAP    /    Gaia DR4 epoch velocities",color=MUTED,fontsize=11)
    for i,(n,label,color) in enumerate([(12254688,"SLB3 control",TEAL),(7190639,"Previous candidate",BLUE)]):
        x = .07+.49*i
        r = next(a for a in rows(RESULTS/"astrometry_checks.csv") if int(a["number"])==n)
        v = next(a for a in rows(RESULTS/"velocity_checks.csv") if int(a["number"])==n)
        c,p,e,w,tp,k = [float(r[q]) for q in ("bkjd","clock","clock_e","clock_w_rad","clock_tp","clock_dark_k")]
        f.text(x,.863,f"KIC {n}   ·   {label}",color=color,weight="bold",fontsize=13)
        f.text(x,.83,f"P = {p:.5f} d      /      Astrometric Δχ² = {float(r['delta_clock']):.2f}",fontsize=10)
        star = Visits(n)
        for a in rows(RESULTS/"visits.csv"):
            if a["test"]!=f"{n}-pair":
                continue
            j = int(a["cycle"])
            sec = int(a["sector"])
            d = star.curves[sec]
            t = d["time"]-float(a["bkjd"])
            use = (abs(t)<2.5)&(abs(t)>.7)
            y = d["pdc"]-np.polyval(np.polyfit(t[use],d["pdc"][use],2),t)
            ax = f.add_axes([x,.681-.138*j,.384,.122])
            ax.axhspan(-2.,2.,facecolor="#F7F9FA")
            ax.axvspan(-.5,.5,lw=0,color=color,alpha=.08)
            ax.axhline(0.,color=MUTED,lw=.5)
            m = abs(t)<1.5
            ax.scatter(t[m],y[m]*1.e3,color=color,s=8,lw=0)
            ax.set(xlim=(-1.5,1.5),ylim=(-.66,1.45),xticks=np.arange(-1.5,1.6,.5))
            ax.tick_params(labelbottom=j==2)
            if j==1:
                ax.set_ylabel("Relative flux (ppt)")
            if j==2:
                ax.set_xlabel("Days from predicted center")
            ax.text(.03,.77,f"Q{sec}   ·   {float(a['bkjd']):.3f}",transform=ax.transAxes,fontsize=8.5)
            if not a["z"]:
                ax.text(.98,.77,"Flank gap",transform=ax.transAxes,ha="right",color=RED)
        sid = next(a["source_id"] for a in rows(RESULTS/"spectroscopy.csv") if int(a["number"])==n)
        t,y,s = measurements([q for q in rows(epochs(sid,"EPOCH_PARAMETERS_RVS_SINGLE"))
                              if q["rv_validity_flag"].lower()=="true" and q["rv_invalid_reason"]=="0"])
        phase = ((t-c)/p+.5)%1.-.5
        grid = np.linspace(-.5,.5,501)
        u = ep.rv([p,1.,e,w,tp,0.],c+grid*p)
        ax = f.add_axes([x,.143,.384,.162])
        ax.axhline(0.,color=MUTED,lw=.5)
        ax.plot(grid,k*u,color=color,lw=2,label="Dark companion")
        ax.plot(grid,float(v["signed_k"])*u,color=INK,ls="--",lw=1.2,label="RV fit")
        for group in np.array_split(np.argsort(phase),8):
            def avg(a):
                return np.average(a[group],weights=s[group]**-2)
            ax.errorbar(avg(phase),avg(y)-float(v["gamma"]),np.sum(s[group]**-2)**-.5,
                        fmt="o",ms=4,color=INK,elinewidth=1,capsize=2)
        ax.set(xlim=(-.5,.5),xlabel="Orbital phase relative to pulse",ylabel="RV − γ (km/s)")
        f.text(x,.322,f"{len(t)} RVs     /     Fitted K = {float(v['signed_k']):.2f} ± {float(v['error_k']):.2f} km/s     /     Predicted {k:.2f}",fontsize=9)
    f.text(.07,.059,"Shading marks a one-day window. The Q15 flank gap excludes that visit from the strict repeat measurement.",fontsize=9)
    f.text(.07,.032,"Points show weighted phase bins. Solid curves assume a dark companion. Dashed curves fit the signed amplitude to individual visits.",fontsize=9,color=MUTED)
    finish(f,RESULTS/"repeats.pdf")


if __name__=="__main__":
    page()
    repeats()

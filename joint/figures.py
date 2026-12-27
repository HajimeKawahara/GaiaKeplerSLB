"""Illustrated checks for the three candidate systems. North is up and east right."""
from datetime import datetime,timezone
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
from matplotlib.backends.backend_pdf import PdfPages
from scipy.ndimage import map_coordinates
from scipy.linalg import cho_solve,cho_factor
from scipy.special import logsumexp
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from .inputs import IDS,PRI,WORK,OUT,RAW,STARS,rows
from .primary import baseline,representative
from .model import predict,Model
from .measurements import series,velocities
from .spectra import prepare,CONTROL
from .dips import CANDIDATES

INK="#162e43";GRAY="#496475";BLUE="#1169ac";RED="#bc4518";TEAL="#00796b";LIGHT="#dbeaf4"
COLORS=(BLUE,RED,TEAL)
plt.rcParams.update({"font.size":9,"axes.labelsize":9,"axes.titlesize":10.5,"axes.titleweight":"bold",
    "text.color":INK,"axes.labelcolor":INK,"axes.edgecolor":"#b4c5cd","xtick.color":GRAY,"ytick.color":GRAY,
    "axes.spines.right":False,"axes.spines.top":False,"xtick.labelsize":8.2,"ytick.labelsize":8.2,
    "legend.frameon":False,"legend.fontsize":8,"pdf.fonttype":42,"axes.titlepad":7,"axes.linewidth":.7,
    "axes.facecolor":"#fcfdfe","savefig.facecolor":"white","mathtext.fontset":"dejavusans"})


def page(title,sub,foot,no):
    fig=plt.figure(figsize=(12.4,8.8))
    fig.text(.054,.944,title,fontsize=19,weight="bold")
    fig.text(.055,.906,sub,fontsize=10,color=GRAY)
    fig.text(.957,.949,f"KEPLER   /   GAIA DR4       {no:02}",ha="right",color=TEAL,fontsize=10,weight="bold")
    fig.add_artist(plt.Line2D([.055,.955],[.886,.886],transform=fig.transFigure,color=INK,lw=.9))
    fig.text(.055,.027,foot,color=GRAY,fontsize=8.6)
    return fig


def select(name,n):
    return [r for r in rows(OUT/(name+".csv")) if int(r["number"])==n]


def save(pdf,fig,name):
    pdf.savefig(fig,dpi=185)
    if name:fig.savefig(OUT/(name+".png"),dpi=158)
    plt.close(fig)


def mosaic(ax,n):
    a=STARS[n]
    ra,dec,pmra,pmdec=[float(a[k]) for k in ("ra","dec","pmra","pmdec")]
    origin=SkyCoord(ra*u.deg,dec*u.deg).spherical_offsets_by(-19.1*pmra*u.mas,-19.1*pmdec*u.mas)
    x,y=np.meshgrid(np.arange(-27.,28.),np.arange(-27.,28.))
    sky=origin.spherical_offsets_by(x*u.arcsec,y*u.arcsec)
    images=[]
    for p in sorted((RAW/str(n)).glob("ji*.fits")):
        with fits.open(p) as h:
            head=h[0].header
            assert head["UT_DATE"].startswith("9806")
            v=(h[0].data.astype(float)-head['SKYVAL'])*10**(.4*(21-head["MAGZP"]))
            i,j=WCS(head).world_to_pixel(sky)
            images.append(map_coordinates(v,[j,i],order=1,mode="constant",cval=np.nan))
    m=np.nanmean(images,axis=0)
    assert np.isfinite(m).all()
    ax.imshow(np.arcsinh(m/1.6),origin="lower",cmap="Greys",vmin=-.7,
              vmax=np.percentile(np.arcsinh(m/1.6),99.8),extent=(-27.5,27.5,-27.5,27.5),interpolation="bilinear")
    f=np.load(WORK/f"{n}_{PRI[n][0][0]}_field.npz")
    pos=(f["positions"]-f["positions"][0])@f["J"].T
    ax.scatter(*pos[1:].T,s=17,linewidth=.85,facecolor="none",edgecolor=BLUE)
    ax.scatter(0,0,marker="+",s=100,lw=1.5,c=RED)
    ax.plot([-21,-17.02],[-20,-20],lw=2,c=INK)
    ax.text(-21,-17,"1 px",size=7.2,color=INK)
    ax.set(xlim=(-25,25),ylim=(-25,25),xticks=[-20,0,20],yticks=[-20,0,20])


def positions(ax,n,mode):
    limits={5015667:.84,4751561:1.05,7190639:3.9 if mode=="reference" else 1.75}
    lim=limits[n]
    ax.axhline(0,color="#b1c3cf",lw=.6)
    ax.axvline(0,color="#b1c3cf",lw=.6)
    for j,(s,c) in enumerate(PRI[n]):
        f=np.load(WORK/f"{n}_{s}_{mode}.npz")
        if mode=="reference":
            mocks=f["mocks"]
        else:
            mocks=np.load(WORK/f"{n}_{s}_field_aligned.npz")["mocks"][:,:2]
        med=np.median(mocks,axis=0)
        r=np.linalg.norm(mocks-med,axis=1)
        val=np.linalg.norm(f["sky"]-med)
        tail=(1+np.sum(r>=val))/(len(r)+1)
        color=COLORS[j]
        ax.scatter(*mocks.T,s=8 if mode=="reference" else 3.3,c=color,alpha=.31 if mode=="reference" else .12,
                   linewidths=0,rasterized=True)
        ax.add_patch(Circle(med,np.percentile(r,95),fill=False,ls="--",lw=1,color=color))
        ax.scatter(*f["sky"],s=65,c=color,edgecolor="white",lw=.9,marker="D",zorder=6)
        ax.text(1.055,.90-.29*j,f"Q{s}\n{val:.2f}″\n{tail:.1%}",color=color,
                fontsize=8.7,transform=ax.transAxes,va="top",linespacing=1.22)
    ax.scatter(0,0,s=62,c=INK,lw=1.15,marker="+",zorder=5)
    ax.set(xlim=(-lim,lim),ylim=(-lim,lim),aspect="equal")


def localization():
    fig=page("Where did the pulses originate?",
       "2MASS J in June 1998 with nearby Gaia sources     /     Diamonds mark observed offsets. Dashed circles enclose 95% of the injections.",
       "All offsets in arcsec. Labels give the quarter, radial offset from the mock median and upper-tail rank. Overlapping trials are correlated. Q15 has a short right flank.",2)
    grid=fig.add_gridspec(3,3,left=.075,right=.945,top=.833,bottom=.103,hspace=.33,wspace=.13)
    for i,n in enumerate(IDS):
        for j,label in enumerate(("2MASS and Gaia field","Quarter reference  ·  67 trials","Registered target  ·  1,023 trials")):
            a=fig.add_subplot(grid[i,j])
            if j==0:mosaic(a,n)
            else:positions(a,n,("reference","field")[j-1])
            if not i:a.set_title(label)
            if not j:a.set_ylabel(f"KIC {n}\nNorth (″)",weight="bold",labelpad=7)
            if i==2:a.set_xlabel("East (″)")
    return fig


def image_panel(a,v,d,ref=False,center=False):
    xx,yy=d["xy"].T
    y=np.full((1+max(yy),1+max(xx)),np.nan)
    y[yy,xx]=v
    a.imshow(y,origin="lower",interpolation="none",cmap="cividis" if ref else "RdBu_r",
             vmin=0 if ref else -1.,vmax=1.)
    if center:
        a.scatter(*d["center"],s=43,lw=1.1,marker="+",color="#101010")
        a.scatter(*d["observed"],s=35,linewidth=.9,facecolors="none",edgecolors="gold")
    a.set_xticks([]);a.set_yticks([])
    for sp in a.spines.values():sp.set_visible(False)


def stamps():
    fig=page("Kepler target pixels at each pulse",
       "Detector coordinates     /     A positive PRF and fitted background plane describe the quarter reference and the in-minus-out image.",
       "The model and residual use the same symmetric scale as the observed difference in each row. Red is positive. Crosses mark reference centroids and rings mark the excess.",3)
    grid=fig.add_gridspec(5,5,left=.083,right=.944,top=.82,bottom=.082,hspace=.24,wspace=.18,
                          width_ratios=(1,1,1,1,1.2))
    items=[(n,s) for n in IDS for s,_ in PRI[n]]
    for i,(n,s) in enumerate(items):
        d=np.load(WORK/f"{n}_{s}_reference.npz")
        y=d["difference"];f=d["fit"]
        scale=max(abs(y).max(),abs(f).max())
        for j,(label,v) in enumerate(zip(["Quarter mean","Pulse difference","Fitted image","Residual"],
                     [d["ref"]/max(d["ref"]),y/scale,f/scale,(y-f)/scale])):
            a=fig.add_subplot(grid[i,j])
            image_panel(a,v,d,j==0,j==1)
            if j==0:a.set_ylabel(f"{n}    Q{s}",fontweight="bold",labelpad=9)
            if not i:a.set_title(label)
        a=fig.add_subplot(grid[i,4]);a.axis("off")
        if not i:a.set_title("Cadence checks",loc="left")
        r=next(r for r in select("pixels",n) if int(r["quarter"])==s and r["mode"]=="reference")
        a.text(.01,.83,f"Peak pixel   {scale:.2f} e⁻ s⁻¹\nIn / left / right   {r['inside']} / {r['left']} / {r['right']}\n"
               f"Offset   {float(r['offset_arcsec']):.2f}″\nMock radius, 95%   {float(r['q95']):.2f}″",
               transform=a.transAxes,fontsize=9.3,va="top",linespacing=1.44)
    return fig

def band(a,t,y,color=BLUE,legend=None):
    l,m,h=np.percentile(y,[16,50,84],axis=0)
    a.fill_between(t,l,h,color=color,alpha=.19,lw=0)
    a.plot(t,m,color=color,lw=1.6,label=legend)


def al_visits(m,x,sign):
    t,y,e,s,c,dt,col,pf,j=m.al.T
    east,north=predict(x,t,2)[0].T
    if sign<0:
        sn,cs=np.sin(x[5]),np.cos(x[5])
        u=east*sn+north*cs
        east,north=2*sn*u-east,2*cs*u-north
    model=east*s+north*c
    A=np.c_[100*s,100*c,100*s*dt,100*c*dt,col,.02*pf]
    w=e*e+np.exp(2*x[18])
    v=np.exp(2*x[19])
    C=np.diag(w)+v*(j[:,None]==j)
    nuisance=A@(A.T@cho_solve(cho_factor(C+A@A.T),y-model-pf*x[11]))
    data=y-pf*x[11]-nuisance
    h=np.unique(j)
    def mean(a):
        return np.bincount(j.astype(int),a/w)[h.astype(int)]/den
    den=np.bincount(j.astype(int),1/w)[h.astype(int)]
    return mean(t),mean(model),mean(data),np.sqrt(1/den+v)


def get(n):
    with np.load(OUT/f"{n}.npz") as h:
        q,z,sign=h["q"],h["z"],h["sign"]
    m=Model(n)
    i=representative(q,z)
    return m,q,z,q[i],al_visits(m,q[i],sign[i])


def primary(a,m,q,x,res=None):
    n=m.n
    span=1.18 if n==7190639 else .78
    grid=np.linspace(-span,span,401)
    y=predict(x,x[1]+grid,1)[0]
    a.axhline(0,lw=.6,c=GRAY)
    for k,(s,_) in enumerate(PRI[n]):
        f=m.phot[m.phot[:,4]==k]
        t,v=f[:,0],f[:,1]
        p=predict(x,t,1)[0].sum(axis=1)
        base,_=baseline(f,x,p)
        d=t-x[1]-k*x[0]
        c=(v-base)/(1+base*1.e-6)
        a.scatter(d,c,c=COLORS[k],s=11 if n==7190639 else 13,alpha=.6,lw=0,label=f"Q{s}")
        if res is not None:
            res.scatter(d,c-p,c=COLORS[k],s=8,alpha=.67,lw=0)
    # Plot the uncertain shape relative to each realization's own centre.
    draws=q[::24].copy()
    draws[:,1]=0.
    band(a,grid,predict(draws,grid,1).sum(axis=2),INK)
    if res is not None:
        a.plot(grid,y[:,1],color=RED,lw=1.1,ls="--",label="WD transit")
        a.plot(grid,y[:,0],color=TEAL,lw=.95,ls=":",label="Lens")
        res.axhline(0,lw=.7,color=GRAY);res.set(xlim=(-span,span),xlabel="Time from model centre (d)",ylabel="Residual")
        a.tick_params(labelbottom=False)
    else:a.set_xticks([-1,0,1] if n==7190639 else [-.5,0,.5])
    a.legend(loc="upper left",ncol=1 if n!=7190639 else 2,handlelength=1.1,borderaxespad=.3,
             handletextpad=.35,columnspacing=.9)
    a.set(xlim=(-span,span))
    low,high={5015667:(-2600,8100),4751561:(-2400,8100),7190639:(-680,1750)}[n]
    a.set_ylim(low,high)


def rv(a,n,q,z,summary=False):
    samples=q[::18]
    if n==7190639:
        y0=np.median(q[:,20])
        obs=velocities(n)
        for ground,color,label in [(0,INK,"Gaia RV"),(1,RED,"LAMOST")]:
            t,y,e=obs[obs[:,3]==ground,:3].T
            a.errorbar(t,y,e,fmt="o",color=color,ms=3.5 if not ground else 5,
                       ecolor=GRAY if not ground else RED,elinewidth=.65,alpha=.85,label=label)
        t=np.linspace(np.min(obs[:,0])-65,np.max(obs[:,0])+125,801)
        band(a,t,predict(samples,t)+samples[:,20,None],BLUE)
        a.set_ylabel("RV (km s⁻¹)")
        a.axhline(y0,ls="--",lw=.7,c=GRAY)
        a.legend(loc="upper right",ncol=2)
    else:
        times=prepare(n)[0]
        start=min(times.min(),velocities(n)[0,0]) if n==4751561 else times.min()
        t=np.linspace(start-60,times.max()+120,651)
        band(a,t,predict(samples,t),BLUE)
        a.axhline(0,ls="--",lw=.7,c=GRAY)
        a.set_ylim(-15,15)
        a.set_ylabel("RV − γ (km s⁻¹)")
        a.scatter(times,np.full(len(times),-13.2),marker="|",s=26,c=TEAL,lw=.8)
        a.text(.98,.89,f"{len(times)} spectra   ·   no valid epoch RV",transform=a.transAxes,
               color=TEAL,ha="right",size=8.4)
        if n==4751561:
            t0,y,e=velocities(n)[0,:3]
            a.axvline(t0,ls=":",c=RED,lw=1.2)
            if not summary:
                a.text(.02,.09,f"LAMOST   {y:.1f} ± {e:.1f} km s⁻¹ (absolute)",transform=a.transAxes,color=RED)
    a.set_xlim(t[0],t[-1])


def compare(a,data):
    t,h,y,e=data
    lim=max(abs(h).max()*1.25,.4)
    r=max(abs(y).max()*1.12,lim)
    a.plot([-lim,lim],[-lim,lim],lw=1.3,c=RED)
    a.errorbar(h,y,e,fmt="o",color=BLUE,ms=3.4,alpha=.7,ecolor="#8caabb",elinewidth=.65)
    a.set(xlim=(-lim,lim),ylim=(-r,r),ylabel="Observed AL (mas)")


def overview(bank):
    fig=page("Three Kepler self-lensing candidates",
          "Shared-orbit fits     /     Kepler pulses and possible eclipses, Gaia astrometry and available velocities. All inferences assume a white dwarf.",
          "Blue or black bands span the middle 68%. AL points are field-transit means after nuisance subtraction. Teal ticks show spectra only. The two upper RV curves are predictions.",1)
    g=fig.add_gridspec(3,3,left=.090,right=.956,top=.828,bottom=.109,wspace=.30,hspace=.37,width_ratios=(1.15,1.,1.13))
    for i,n in enumerate(IDS):
        m,q,z,x,data=bank[n]
        a,b,c=[fig.add_subplot(g[i,j]) for j in range(3)]
        primary(a,m,q,x)
        a.set_ylabel(f"KIC {n}\nKepler (ppm)",weight="bold")
        compare(b,data)
        rv(c,n,q,z,True)
        params={v["parameter"]:float(v["p50"]) for v in select("posterior",n)}
        p,mass=params["period_d"],params["mass_wd_msun"]
        a.text(.98,.94,f"P = {p:,.2f} d\nM₂ = {mass:.3f} M☉",transform=a.transAxes,
               ha="right",va="top",fontsize=8.4,color=INK)
        if i==0:
            a.set_title("Pulse and model");b.set_title("Gaia along-scan displacement");c.set_title("Line-of-sight velocity")
        if i==2:
            a.set_xlabel("Time from model centre (d)");b.set_xlabel("Model AL (mas)");c.set_xlabel("BKJD (TDB)")
    return fig


def rear_panel(a,n,q,z):
    from .eclipse import at
    c=q[:,1]+z[:,14]
    with np.load(WORK/f"{n}_before.npz") as d:pre=d["centers"]
    dur=np.median(2*np.sqrt(np.maximum(0,1-z[:,15]**2))/z[:,16])
    with np.load(WORK/f"{n}_precision.npz") as f:t,r,ok=at(f["table"],f["precision"],dur)
    limits=np.percentile(pre,[.8,99.2])
    ax=a[0]
    ax.hist(pre,bins=70,range=limits,weights=np.ones_like(pre)/len(pre),histtype="step",color=GRAY,lw=1.2,label="Before eclipse test")
    ax.hist(c,bins=70,range=limits,weights=np.ones_like(c)/len(c),histtype="stepfilled",alpha=.36,color=TEAL,label="After test")
    ax.set(xlim=limits,ylabel="Probability / bin")
    ax.tick_params(labelbottom=False)
    ax.legend(loc="upper right",fontsize=7.8,handlelength=1.)
    ax=a[1]
    ax.axhline(0,color=GRAY,lw=.6)
    ax.plot(t,np.where(ok,r,np.nan),color=BLUE,lw=.7)
    if n==5015667:
        ax.axvspan(1231.55,1232.62,color=RED,alpha=.45)
    ax.set(xlim=limits,ylim=(-5.3,5.3),ylabel="Dip score",xlabel="Rear conjunction, cycle 0 (BKJD)")


def object_page(bank,n,no):
    m,q,z,x,data=bank[n]
    params={v["parameter"]:float(v["p50"]) for v in select("posterior",n)}
    p,mass,k=params["period_d"],params["mass_wd_msun"],params["rv_k_kms"]
    fig=page(f"KIC {n}     /     Joint solution",
       f"P = {p:,.4f} d      ·      M₂ = {mass:.3f} M☉      ·      K₁ = {k:.2f} km s⁻¹      ·      {len(m.al):,} AL CCDs in {len(data[0])} crossings      ·      {len(m.phot)} primary samples",
       "Top left shows local baseline removal. Lower right uses a fixed-duration, ≥80% sampled scan for context. The likelihood uses each orbit’s actual duration and partial coverage.",no)
    grid=fig.add_gridspec(2,2,left=.085,right=.955,bottom=.116,top=.815,hspace=.43,wspace=.25)
    def panels(i,j,f=2.9):
        g=grid[i,j].subgridspec(2,1,height_ratios=(f,1),hspace=.075)
        return fig.add_subplot(g[0]),fig.add_subplot(g[1])
    p,r=panels(0,0)
    primary(p,m,q,x,r)
    p.set_title("Kepler long cadence and model components",loc="left")
    p.set_ylabel("Flux (ppm)")
    a=fig.add_subplot(grid[0,1])
    rv(a,n,q,z);a.set_xlabel("BKJD (TDB)")
    a.set_title("Primary RV and measurements" if n==7190639 else "Predicted primary RV and observation times",loc="left")
    a,r=panels(1,0)
    t,h,y,e=data
    a.errorbar(t,y,e,fmt=".",ms=4,color=INK,ecolor=GRAY,elinewidth=.7,label="FoV mean")
    a.scatter(t,h,marker="_",c=RED,lw=1.7,s=55,label="Projected model",zorder=3)
    a.set_title("Gaia after position, motion, colour and parallax removal",loc="left")
    a.legend(ncol=2,loc="upper right")
    a.set_ylabel("AL (mas)");a.margins(y=.21)
    a.tick_params(labelbottom=False)
    r.axhline(0,lw=.7,c=GRAY)
    r.scatter(t,(y-h)/e,c=BLUE,s=9,alpha=.75,lw=0)
    r.set(xlim=a.get_xlim(),ylabel="Res. / σ",xlabel="BKJD (TDB)")
    pair=panels(1,1,1.)
    pair[0].set_title("Rear conjunction timing and local depth scan",loc="left")
    rear_panel(pair,n,q,z)
    return fig

def spectroscopy():
    fig=page("Can Gaia spectra recover the velocity swing?",
      "Ca II triplet at fixed phase     /     A negative semi-amplitude reverses the orbit. The grey line marks the positive prediction.",
      "The spectra overlap the Gaia RV measurements. Coadds in each bin fit their own line depth and offset. Open markers include uncertain visits. All curves are template diagnostics.",7)
    g=fig.add_gridspec(3,2,left=.084,right=.952,top=.813,bottom=.107,wspace=.24,hspace=.51)
    for j,n in enumerate(IDS[:2]):
        a=fig.add_subplot(g[0,j])
        for strict,ground,col,name in ((False,False,BLUE,"RVS"),(True,False,TEAL,"Strict"),
                                       *(([(False,True,RED,"RVS + LAMOST")]) if n==4751561 else [])):
            d=np.load(WORK/f"{n}_rvs_{int(strict)}_{int(ground)}.npz")
            k=d["k"][3:]
            y=logsumexp(d["ll"][3:],axis=1)
            a.plot(k,y-np.interp(0,k,y),color=col,label=name,lw=1.5)
        a.axhline(0,lw=.6,c=GRAY)
        a.axvline(d["k"][1],c=INK,alpha=.36,lw=2)
        a.set(xlim=(-50,50),xlabel="Signed K (km s⁻¹)",ylabel="Δ log L vs constant")
        a.set_title(f"KIC {n}    ·    no valid Gaia epoch velocities",loc="left")
        a.legend(ncol=3,loc="upper left");a.margins(y=.25)
    for j,n in enumerate((7190639,CONTROL)):
        a=fig.add_subplot(g[1,j])
        for strict,col,name in ((False,BLUE,"All selected"),(True,TEAL,"Strict")):
            d=np.load(WORK/f"{n}_rvs_{int(strict)}_0.npz")
            k=d["k"][3:]
            y=logsumexp(d["ll"][3:],axis=1)
            a.plot(k,np.exp(y-y.max()),lw=1.8,color=col,label=name)
        a.axvline(d["k"][1],color=INK,alpha=.36,lw=2)
        valid=next(r for r in rows(OUT.parent/"velocity_checks.csv") if int(r["number"])==n and r["selection"]=="valid")
        mu,s=[float(valid[k]) for k in ("signed_k","error_k")]
        a.plot(k,np.exp(-.5*((k-mu)/s)**2),ls="--",c=RED,label="Valid RVs")
        a.legend(loc="upper left")
        a.set(xlim=(-7.,21.),ylim=(0,1.08),xlabel="Signed K (km s⁻¹)",ylabel="Relative likelihood")
        a.set_title(f"KIC {n}    ·    "+("repeating candidate" if j==0 else "SLB3 control"),loc="left")
        b=fig.add_subplot(g[2,j])
        r=select("coadds",n)
        x,l,m,h=np.array([[float(v[u]) for u in ("mean_relative","v16","v50","v84")] for v in r]).T
        b.errorbar(x,m,[m-l,h-m],fmt="o",mfc="white",mec=BLUE,c=BLUE,capsize=3,ms=6)
        step=np.array([-12,12])
        b.plot(step,step+float(valid["gamma"]),c=RED,lw=1.1)
        b.set(xlabel="Predicted orbital velocity (km s⁻¹)",ylabel="Coadd RV (km s⁻¹)",xlim=(-12,12))
        b.set_title("Five coadds ordered by predicted RV",loc="left")
    return fig


def eclipse_detail():
    fig=page("What limits the eclipse test?",
      "Local checks after the timing search     /     Orange spans show selected windows. Grey crosses show flagged samples. Negative flux indicates dimming.",
       "Local quadratics use out-of-window data. Gaps carry no weight. Q12 loses most of the matching epoch. Q13 shows elevated particle flags.",8)
    g=fig.add_gridspec(3,2,left=.082,right=.957,top=.824,bottom=.11,wspace=.21,hspace=.44)
    def local(a,n,item):
        s,c,w=item
        d=series(n)[s][1]
        x=d["time"]-c;f=d["pdc"]
        ok=(d["flags"]==0)&np.isfinite(f+x)
        m=ok&(abs(x)<3.)&(abs(x)>.75*w)
        y=1e6*(f/np.nanmedian(f[m])-1)
        slope=np.polyval(np.polyfit(x[m],y[m],2),x)
        a.axhline(0,c=GRAY,lw=.6)
        a.axvspan(-w/2,w/2,color="#e59747",alpha=.17,lw=0)
        a.scatter(x[~ok],(y-slope)[~ok],s=8,c="#93a5af",marker="x",lw=.65)
        a.scatter(x[ok],(y-slope)[ok],s=9,alpha=.78,color=BLUE,lw=0)
        v=780 if n==7190639 else 2900
        a.set(xlim=(-2.5,2.5),ylim=(-v,v),ylabel="PDCSAP (ppm)",xlabel=f"Time from BKJD {c:.3f} (d)")
        a.set_title(f"KIC {n}    ·    Q{s}",loc="left")
    local(fig.add_subplot(g[0,0]),5015667,CANDIDATES[5015667][0])
    a=fig.add_subplot(g[0,1])
    with np.load(WORK/"5015667_1232_channel.npz") as d:
        t=d["time"]-1232.14
        a.plot(t,100*d["cosmic"],c=TEAL,lw=1.3)
    a.axvspan(-.28,.28,color="#e59747",alpha=.17,lw=0)
    a.set(xlim=(-2.5,2.5),ylim=(0,102),ylabel="Flagged controls (%)",xlabel="Time from BKJD 1232.140 (d)")
    a.set_title("Q13    ·    cosmic-ray flags on the same output",loc="left")
    for i,n in enumerate(IDS[1:]):
        for j in (0,1):local(fig.add_subplot(g[i+1,j]),n,CANDIDATES[n][j])
    return fig


def repetition(bank):
    n=7190639
    m,q,z,x,al=bank[n]
    fig=page("KIC 7190639     /     A test across missions",
       "One clock for three Kepler events. The TESS epoch is fixed by the Kepler prediction. Only sector 14 provides useful coverage near a predicted pulse.",
       "Kepler points use a separate quadratic baseline per visit. TESS pipelines share the same sector. Empirical TESS uncertainties use off-time fits, with correlated placements.",9)
    g=fig.add_gridspec(3,2,left=.084,right=.956,top=.818,bottom=.109,hspace=.49,wspace=.25)
    for k,(s,_) in enumerate(PRI[n]):
        a=fig.add_subplot(g[k,0])
        f=m.phot[m.phot[:,4]==k]
        t,y=f[:,:2].T
        p=predict(x,t,1)[0].sum(axis=1)
        b,_=baseline(f,x,p)
        a.scatter(t-x[1]-x[0]*k,(y-b)/(1+b*1.e-6),s=11,lw=0,c=COLORS[k],alpha=.77)
        span=np.linspace(-2.,2.,600)
        a.plot(span,predict(x,x[1]+span,1)[0].sum(axis=-1),lw=1.35,c=INK)
        a.axhline(0,c=GRAY,lw=.5)
        a.set(xlim=(-2,2),ylim=(-720,1450),xlabel="Time from model centre (d)",ylabel="Kepler (ppm)")
        a.set_title(f"Q{s}    ·    BKJD {x[1]+k*x[0]:.3f}"+("    ·    right flank missing" if k==2 else ""),loc="left")
    a=fig.add_subplot(g[0,1])
    tests=[r for r in select("tess",n) if r["sector"]=="14"]
    for i,r in enumerate(tests):
        a.errorbar(float(r["amp_ppm"]),4-i,xerr=float(r['scatter_ppm']),color=BLUE if i<4 else TEAL,fmt="o",capsize=3)
    a.axvline(0,c=GRAY,lw=.7)
    a.axvline(800,c=RED,lw=1.1,ls="--")
    a.set(yticks=range(5),yticklabels=["PRF","SAP","QLP large","QLP small","QLP"],ylim=(-.6,4.6),
          xlabel="Pulse amplitude at the predicted time (ppm)")
    a.set_title("TESS sector 14    ·    four apertures and the PRF",loc="left")
    a=fig.add_subplot(g[1,1])
    with np.load(WORK/"tess.npz") as f:
        t=f["time"]-f["center"];y=f["ppm"]
    m1=(abs(t)<2.5)&(abs(t)>.6)
    residual=y-np.polyval(np.polyfit(t[m1],y[m1],2),t)
    a.axvspan(-.5,.5,color=BLUE,alpha=.08)
    a.scatter(t,residual,c=GRAY,s=4,alpha=.3)
    for start in np.arange(-2.5,2.5,.2):
        r=residual[(t>=start)&(t<start+.2)]
        if len(r)>3:a.errorbar(start+.1,np.mean(r),np.std(r)/np.sqrt(len(r)),fmt="o",color=TEAL,ms=3,lw=.75)
    a.plot(span,predict(x,x[1]+span,1)[0].sum(axis=-1),lw=1.1,c=RED,ls="--")
    a.set(xlim=(-2.5,2.5),ylim=(-12000,12000),ylabel="TESS PRF (ppm)",xlabel="Time from predicted centre (d)")
    a.set_title("TESS pixels    ·    Kepler profile in red for scale",loc="left")
    a=fig.add_subplot(g[2,1])
    for i,r in enumerate(rows(OUT/"timing_7190639.csv")):
        l,m1,h=[(float(r[k])-6916.)*24 for k in ("p025","p50","p975")]
        a.errorbar(m1,4-i,xerr=[[m1-l],[h-m1]],fmt="o",ms=4,capsize=2,color=RED if i==1 else BLUE)
    a.set(yticks=range(5),yticklabels=["Flags","Narrow","SAP","No Q15","Base"],ylim=(-.6,4.6),xlabel="Hours from BKJD 6916.0 (2027 Dec 9, 12 h TDB)")
    a.set_title("Next pulse    ·    95% intervals before the eclipse test",loc="left")
    return fig


if __name__=="__main__":
    bank={n:get(n) for n in IDS}
    day=datetime(2026,12,27,tzinfo=timezone.utc)
    with PdfPages(OUT/"joint.pdf",metadata={"Title":"Kepler and Gaia self-lensing follow-up",
                  "CreationDate":day,"ModDate":day}) as pdf:
        save(pdf,overview(bank),"overview")
        save(pdf,localization(),"localization")
        save(pdf,stamps(),None)
        for j,n in enumerate(IDS):save(pdf,object_page(bank,n,4+j),str(n))
        save(pdf,spectroscopy(),None)
        save(pdf,eclipse_detail(),None)
        save(pdf,repetition(bank),"repeat")

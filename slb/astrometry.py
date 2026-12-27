"""Conjunction checks using field-of-view means of Gaia DR4 epoch astrometry."""
from urllib.parse import urlencode
import numpy as np
from astropy.table import Table
from astropy.time import Time
from .archive import DATA, get, rows
from .orbits import CAT, record, TCB_RATE
from scripts.search.selection6 import epoch_prediction as ep


def epochs(sid,kind="EPOCH_ASTROMETRY"):
    ast = kind in ("EPOCH_ASTROMETRY","EPOCH_SPECTRUM_RVS")
    p = dict(ID=sid,RELEASE="Gaia DR4",LINKING_PARAMETER="SOURCE_ID",DATA_STRUCTURE="DATAMODEL_GAIA",
             RETRIEVAL_TYPE=kind,FORMAT="VOTABLE" if ast else "CSV")
    url = "https://gea.esac.esa.int/data-server/data?"+urlencode(p)
    return get(url,DATA/"targets"/sid/(kind+(".vot" if ast else ".csv")))


def transit_means(sid):
    table = Table.read(epochs(sid),format="votable")
    assert all(str(s)==sid for s in table["source_id"]) and len(set(table["transit_id"]))==len(table)
    result = []
    for row in table:
        t,pa,al,err = [np.asarray(row[k][1:10],float) for k in
               ("obs_time_tcb","scan_pos_angle","centroid_pos_al","centroid_pos_error_al")]
        ok = np.asarray(row["used_by_agis_al"][1:10],bool) & np.isfinite(t+pa+al+err) & (err>0)
        pf = row["parallax_factor_al"]
        if ok.sum()<4 or not np.isfinite(pf):
            continue
        weights = err[ok]**-2
        def mean(x):
            return np.average(x[ok],weights=weights)
        result.append([(mean(t)+float(row["obs_time_bary_corr"]))/86400e9,mean(pa),mean(al),
                       weights.sum()**-.5,pf,ok.sum()])
    t,pa,al,err,pf,n = np.array(result).T
    t = Time(2455197.5,t,format="jd",scale="tcb").tdb.jd-2454833.
    s,c = np.sin(np.radians(pa)),np.cos(np.radians(pa))
    y = (t-3104)/365.25
    return t,al,err,np.column_stack([s,c,y*s,y*c,pf]),int(n.sum())


def orbit(n):
    r = next(r for r in rows(CAT/"solutions.csv") if r["number"]==str(n) and r["table"]=="oo")
    q = record(r)
    p = float(q["period_days"])*TCB_RATE
    # Orbit and epoch times in BKJD throughout. Both Ω choices describe the same sky fit.
    ref = Time(2457936.875,format="jd",scale="tcb").tdb.jd-2454833.
    seed = dict(p=p,dp=float(q["sigma_period_days"])*TCB_RATE,e=float(q["eccentricity"]),
                tp=ref+p*float(q["phi_peri_rad"])/(2*np.pi),
                omega=np.radians(float(q["arg_periastron_deg"])),
                ci=np.cos(np.radians(float(q["inclination_deg"]))))
    al = transit_means(r["source_id"])
    model = ep.Conjunction(al,[np.empty(0)]*3,seed)
    return model,al[-1],float(q["parallax_bias_mas"])


def projected(model,fit,c):
    """Choose the node closest to c and propagate local errors to that cycle."""
    cov = ep.covariance(fit)
    p = fit.x[0]
    def prediction(other):
        t = ep.event(fit.x,other)
        k = round((c-t)/p)
        g = ep.jacobian(fit.x,other)[1]
        g[0] += k
        return t+k*p,np.sqrt(g@cov@g),int(other)
    t,err,node = min(map(prediction,(False,True)),key=lambda q:abs(q[0]-c))
    d = model.evaluate(fit.x,True)
    return dict(period=p,period_err=np.sqrt(cov[0,0]),foreground=t,formal_days=err,
                node=node,inc=d["inclination_deg"],e=d["eccentricity"],chi2=d["chi2"],
                dof=len(model.t)-7-len(fit.x),px=d["parallax"],axis=d["axis"])

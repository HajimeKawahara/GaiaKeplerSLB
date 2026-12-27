"""Compare signed velocity predictions with valid Gaia visits and check ground archives."""
import json
from urllib.parse import urlencode
import numpy as np
from astropy.time import Time
from .archive import DATA,RESULTS,get,rows,write
from .astrometry import CAT,epochs,ep
from .catalog import TAP
from .lead import TARGETS,binary
from scripts.search.selection6 import external_catalogs as ec, external_visits as ev


def measurements(use):
    t,y,s = [np.array([float(q[key]) for q in use]) for key in
             ("obs_time_rv","radial_velocity","radial_velocity_error")]
    assert np.all(np.isfinite(t+y+s)&(s>0))
    return Time(2455197.5,t,format="jd",scale="tcb").tdb.jd-2454833.,y,s


def compare(r,visits):
    p,e,w,tp,k = [float(r["clock"+x]) for x in ("","_e","_w_rad","_tp","_dark_k")]
    for selection in ("valid","no_outliers"):
        use = [q for q in visits if selection=="valid" or q["outlier_status"]=="0"]
        t,y,s = measurements(use)
        u = ep.rv([p,1.,e,w,tp,0.],t)
        a = np.column_stack((np.ones_like(u),u))/s[:,None]
        fit = np.linalg.lstsq(a,y/s,rcond=None)[0]
        dk = np.sqrt(np.linalg.inv(a.T@a)[1,1])
        def chi(amp):
            v = y-amp*u
            return np.sum(((v-np.average(v,weights=s**-2))/s)**2)
        yield dict(number=r["number"],selection=selection,used=len(t),period=p,epoch=r["bkjd"],
                   predicted_k=k,signed_k=fit[1],error_k=dk,gamma=fit[0],chi_free=chi(fit[1]),
                   chi_constant=chi(0.),chi_foreground=chi(k),chi_reversed=chi(-k))


def census():
    ec.DATA = ev.DATA = DATA/"external/spectra"
    ec.DATA.mkdir(parents=True,exist_ok=True)
    order = (5015667,4751561,7190639,1429653,12254688)
    stars = {int(r["number"]):r for r in rows(CAT/"matches.csv") if int(r["number"]) in order}
    stars[1429653] = dict(source_id="2051010062540559872",ra=290.76923295763305,dec=37.07117009474328)
    # The sibling's query helper needs a string label. Only sky positions enter the request.
    arg = [dict(stars[n],tic_id=str(n)) for n in order]
    _,low = ec.catalog(arg,"combined",True)
    _,med = ec.catalog(arg,"med_combined",True)
    ev.retrieve(arg,len(arg))
    checks = {r["number"]:r for r in rows(RESULTS/"astrometry_checks.csv")}
    catalog,tests = [],[]
    for n in order:
        sid = stars[n]["source_id"]
        data = list(rows(epochs(sid,"EPOCH_PARAMETERS_RVS_SINGLE")))
        assert all(q["source_id"]==sid for q in data)
        valid = [q for q in data if q["rv_validity_flag"].lower()=="true" and q["rv_invalid_reason"]=="0"]
        if valid and n in (7190639,12254688):
            tests.extend(compare(checks[str(n)],valid))
        group = ev.parse((ev.DATA/(sid+".tsv")).read_bytes())
        found = [q for q in low if q["source_id"]==sid]
        r = dict(number=n,source_id=sid,gaia_visits=len(data),valid=len(valid),dr12_low=len(found),
                 dr12_medium=sum(q["source_id"]==sid for q in med),dr11=len(group["V/162/dr11sl"]),
                 apogee=len(group["III/286/allvis"]),rave=len(group["III/283/ravedr6"]))
        if found:
            assert len(found)==1 and found[0]["gaia_source_id"]==sid
            q = found[0]
            assert all(a["ObsID"]==q["obsid"] for a in group["V/162/dr11sl"])
            r.update(obsid=q["obsid"],arcsec=q["dist_arcsec"],fiber_mask=q["fibermask"])
        if n in TARGETS:
            # The catalog RV is a summary of Gaia data, never an extra epoch.
            query = "SELECT source_id,radial_velocity,radial_velocity_error,bp_rp FROM gaiadr4.gaia_source WHERE source_id="+sid
            f = get(TAP+"?"+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query)),
                    DATA/"targets"/sid/"source.csv")
            g = next(a for a in rows(f) if a["source_id"]==sid)
            r.update(gaia_summary=bool(g["radial_velocity"]))
            if found and g["radial_velocity"]:
                _,header = ec.spectrum(q["obsid"],True)
                event = json.loads((RESULTS/str(n)/"local_fit.json").read_text())
                t = Time(header["DATE-OBS"],scale="utc").tdb.jd-2454833.
                v = event["parameters"]
                z = binary(v)
                offset = z.state(t-event["origin"]-v[1]+z.nearest(),z.a1)[-1]
                r.update(bkjd_approx=t,rv_minus_gamma=offset,
                    lrs_minus_gaia=float(q["rv"])-float(g["radial_velocity"]),
                    formal_error=np.hypot(float(q["rv_err"]),float(g["radial_velocity_error"])))
        catalog.append(r)
    write(RESULTS/"spectroscopy.csv",catalog)
    write(RESULTS/"velocity_checks.csv",tests)


if __name__=="__main__":
    census()

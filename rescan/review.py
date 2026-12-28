"""Join diagnostics by event ID and count repeat matches per target and shifted phase."""
from collections import defaultdict

from slb.archive import PILOT, rows, write
from slb.timing import PHASES
from .search import OUT


def load(sheet):
    return list(rows(OUT/(sheet+".csv")))


def indexed(sheet):
    return {x["event"]: x for x in load(sheet)}


def periastron(r):
    """Closest separation in primary radii in a locked dark orbit."""
    if r.get("companion_mass_msun"):
        p, e, m, r1, m2 = (float(r[h]) for h in ("locked_P", "locked_e", "primary", "radius", "companion_mass_msun"))
        return ((p/365.25)**2*(m+m2))**(1/3)*(1-e)/(.004650467260962157*r1)


def review():
    images, prf, bg = (indexed(x) for x in ("pixels", "prf", "background"))
    sync, spec = (indexed(x) for x in ("coincidence", "sb1"))
    sky = {r["event"]: r for r in load("sb1_sky") if r["floor"] == "0.0"}
    al = {r["event"]: r for r in load("epoch") if r["floor"] != "0.08"}
    al.update({r["clock"]: r for r in load("locked")})
    models = defaultdict(list)
    for r in load("physical"):
        models[r["event"]].append(r)
    repeats = defaultdict(list)
    for r in load("repeat_images"):
        repeats[r["event"].split("/")[0]].append(r)
    stars = {r["number"]: r for r in load("coverage")}

    def common(r, uid, visits):
        star = stars.get(r["number"], r)
        z = al.get(uid, {})
        s, both = spec.get(uid, {}), sky.get(uid, {})
        width = float(r["days"] if "event" in r else r["shape_duration"])
        return dict(number=r["number"], mission=star["mission"], source_id=star["source_id"],
                    match=star["match"], role=star["role"], event=uid, mode=r["mode"],
                    images=len(visits), corrected=sum(v["corrected_status"]=="measured" for v in visits),
                    centered=sum(v["pixel_ok"]=="True" for v in visits),
                    max_peers=max(int(sync[v["event"]]["up"]) for v in visits),
                    epoch_status=z.get("status"), al_delta=z.get("delta"),
                    fit_boundary=z.get("locked_bound"), free_boundary=z.get("free_bound"),
                    outside_period_window=z.get("outside_period_window"), converged=z.get("converged"),
                    valid_rv=z.get("valid_rv"), signed_K=z.get("signed_K"), K_err=z.get("K_err"),
                    dark_K=z.get("expected_K"), al_peri_rstar=periastron(z), sb1_delta=s.get("delta"),
                    sb1_peri_rstar=periastron(s), sb1_full_cycle=width >= float(s["locked_P"]) if s else None,
                    sb1_joint_delta=both.get("joint_delta"), sb1_joint_K=both.get("joint_kms"),
                    sb1_joint_boundary="True" in (both["free_bound"], both["locked_bound"]) if both else None,
                    sb1_joint_outside=both.get("outside"))

    for r in load("events"):
        if r["sign"] != "1":
            continue
        uid = r["event"]
        scene, a = prf.get(uid), bg[uid]
        near = float(scene["fixed_ppm"]) > 0 and float(scene["offset"]) <= float(scene["injection_95"]) if scene else None
        yield dict(**common(r, uid, [images[uid]]), search="single", bkjd=r["bkjd"], days=r["days"],
                   ppm=r["wide_ppm"], old_event=r["old_event"], prior_isolated=r["prior_isolated"],
                   scaled=int(r["scale"] or 0) > 0, relaxed=any(x["relaxed"]=="True" for x in models[uid]),
                   alternate_draws=r["pass_draws"], inside_prf95=near, stronger_up=a["rises"],
                   stronger_down=a["dips"])
    for r in load("periodic"):
        uid = r["clock"]
        if uid in repeats:
            yield dict(**common(r, uid, repeats[uid]), search="repeat", bkjd=r["shape_center"],
                       days=r["shape_duration"], ppm=r["shape_fit_ppm"], period=r["period"],
                       clear=r["clear"], missing=r["missing"], method=r["method"], scale_draws=r["scale_draws"],
                       simultaneous_draws=r["matching"],
                       nearest_widths=r["nearest_widths"])


def shifted():
    controls = set(map(str, PILOT))
    for prefix, sign in [("", 1), ("inverted_", -1)]:
        signals = load(prefix+"periodic")
        for mission in ("Kepler", "K2"):
            numbers = {r["number"] for r in load("coverage") if r["mission"] == mission} - controls
            for i in range(PHASES):
                targets = {r["number"] for r in signals if r["number"] in numbers
                           and str(i) in r["shift_bins"].split()}
                yield dict(mission=mission, sign=sign, shift=i/PHASES, stars=len(targets),
                           targets=" ".join(sorted(targets, key=int)))


if __name__ == "__main__":
    write(OUT/"review.csv", list(review()))
    write(OUT/"repeat_shifts.csv", list(shifted()))

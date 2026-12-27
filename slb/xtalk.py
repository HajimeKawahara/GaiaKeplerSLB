"""Kepler quadrant cross-talk checks on the closest pre-event calibrated full frames."""
from io import BytesIO
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
from .archive import MAST,DATA,CACHE,RESULTS,digest,mast,rows,write
from .catalog import CAT
from .pixels import product,read
from .visits import Visits

FRAMES = {8:"kplr2011024134926",9:"kplr2011145152723"}
BLOCK = 2880
STRIDE = 3*BLOCK+BLOCK*((4*1132*1070+BLOCK-1)//BLOCK)


def channels(s,ch):
    name = FRAMES[s]+"_ffi-cal.fits"
    start = 2*BLOCK+(ch-1)*STRIDE-4*BLOCK
    size = 4*STRIDE
    part = DATA/"kepler/ffi"/f"{name}.{start}-{start+size-1}"
    if not part.exists():
        r = requests.get(MAST+"kepler/ffi/"+name,headers={"Range":f"bytes={start}-{start+size-1}"},timeout=180)
        r.raise_for_status()
        assert r.status_code==206 and len(r.content)==size
        part.parent.mkdir(exist_ok=True,parents=True)
        part.write_bytes(r.content)
    # These legacy extensions have no DATASUM and fail Astropy CHECKSUM.
    # Independently verify every byte of the four complete HDUs on MAST's S3 mirror.
    mirror = CACHE/(name+".range")
    if not mirror.exists():
        r = requests.get("https://stpubdata.s3.amazonaws.com/kepler/public/ffi/"+name,
                         headers={"Range":f"bytes={start}-{start+size-1}"},timeout=180)
        r.raise_for_status()
        assert r.status_code==206 and len(r.content)==size
        mirror.write_bytes(r.content)
    assert digest(part)==digest(mirror)
    with fits.open(BytesIO(fits.PrimaryHDU().header.tostring().encode()+part.read_bytes())) as hd:
        assert len(hd)==5
        for k,h in enumerate(hd[1:]):
            assert h.header["CHANNEL"]==ch+k and h.header["BUNIT"]=="electrons/s"
            yield h,part


def cross(n,s):
    info = Visits(n).info[s][0]
    ch = info["channel"]
    stamp = read(info)
    star = next(q for q in rows(RESULTS/str(n)/"joint.csv") if q["case"]=="reference")
    c,w = float(star["epoch"]),float(star["width"])
    response = next(rows(RESULTS/str(n)/"scene.csv"))
    change = float(response["sum_ppm"])*1.e-6*stamp.raw[stamp.body].sum()
    coeff = np.loadtxt(mast("kepler/fpc/kplr_2015111701_video_crosstalk_rec_src.csv"),delimiter=",")
    coupling = {int(b):k for a,b,k in coeff if int(a)==ch}
    clocks = [r for r in rows(CAT/"ephemerides.csv") if int(r["number"])<200000000]
    import json
    out = []
    for h,f in channels(s,ch):
        channel = h.header["CHANNEL"]
        wcs = WCS(h.header,naxis=2)
        if channel==ch:
            pos = wcs.all_world2pix([[info["image_ra"],info["image_dec"]]],0)[0]
            with fits.open(product(info)) as hd:
                coord = [hd[2].header[k] for k in ("CRVAL1P","CRVAL2P")]
            assert np.linalg.norm(stamp.ax+coord-pos)<.4
            aperture = (stamp.xy[stamp.body]+coord).astype(int)
        k = coupling.get(channel,1.)
        data = h.data
        def electrons(dx,dy):
            x,y = aperture.T
            return np.sum(np.maximum(0,data[y+dy,x+dx]))
        raw = electrons(0,0)
        high = max(electrons(dx,dy) for dx in range(-2,3) for dy in range(-2,3))
        hits = []
        for r in clocks:
            if json.loads(r["channels"]).get(str(s))!=str(channel):
                continue
            p = float(r["period"])
            delta = abs((c-float(r["epoch"])+.5*p)%p-.5*p)
            if delta<w/2:
                xy = wcs.all_world2pix([[float(r["ra"]),float(r["dec"])]],0)[0]
                hits.append((np.linalg.norm(xy-pos),p,r["number"],delta))
        out.append(dict(number=n,section=s,channel=ch,check_channel=channel,frame=FRAMES[s],
            sha256=digest(f),ffi_start=h.header["TSTART"],checksum=h.verify_checksum(),
            coefficient=k,change=change,ref_aperture=raw,max_shifted=high,
            required_donor_change=change/k,ratio_if_total_eclipse=abs(k)*high/change if k<0 else None,
            eclipse_hits=len(hits),nearest_kic=min(hits)[2] if hits else "",
            nearest_px=min(hits)[0] if hits else "",max_period=max((q[1] for q in hits),default=0.)))
    write(RESULTS/str(n)/"crosstalk.csv",out)
    for r in out:
        print(n,r["check_channel"],r["ratio_if_total_eclipse"],r["nearest_px"],r["max_period"])


if __name__=="__main__":
    from .lead import TARGETS
    for n,(s,c,seed) in TARGETS.items():
        cross(n,s)

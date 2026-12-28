"""Bound inverted donor eclipses on Kepler channels using a preceding full frame."""
from io import BytesIO

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

from slb.archive import CACHE, DATA, MAST, digest, mast, write
from slb.inventory import contents, paths
from slb.pixels import product, read
from slb.xtalk import STRIDE, BLOCK
from .review import indexed
from .search import OUT, WORK

# Reuse a frame only within the same group of four channels.
FRAMES = {"2161250-8-n+1": "kplr2011053174401", "5015667-8-n+1": "kplr2011024134926",
          "4751561-9-n+1": "kplr2011145152723", "7190639-P1/-1": "kplr2009170043915",
          "5545740-9-n+1": "kplr2011145152723",
          "7190639-P1/1": "kplr2012310200152", "9703584-12-n+4": "kplr2012060123308"}


def channels(frame, first):
    # The first Q2 extension of this group begins four FITS blocks later than in Q8.
    name = frame + "_ffi-cal.fits"
    start = 2*BLOCK + (first-1)*STRIDE - (0 if frame.startswith("kplr2009") else 4*BLOCK)
    size = 4*STRIDE
    suffix = f"{start}-{start+size-1}"
    part = DATA/"kepler/ffi"/(name+"."+suffix)
    mirror = WORK/(name+"."+suffix)
    if not frame.startswith("kplr2009") and (CACHE/(name+".range")).exists():
        mirror = CACHE/(name+".range")
    for path, url in [(part, MAST+"kepler/ffi/"), (mirror, "https://stpubdata.s3.amazonaws.com/kepler/public/ffi/")]:
        if not path.exists():
            response = requests.get(url+name, headers={"Range":"bytes="+suffix}, timeout=180)
            response.raise_for_status()
            assert response.status_code == 206 and len(response.content) == size
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(response.content)
    assert digest(part) == digest(mirror)
    with fits.open(BytesIO(fits.PrimaryHDU().header.tostring().encode()+part.read_bytes())) as hd:
        assert len(hd) == 5
        for i, h in enumerate(hd[1:]):
            assert h.header["CHANNEL"] == first+i and h.header["BUNIT"] == "electrons/s"
            yield h, part


def bound(r, table):
    k, q, ch = (int(r[key]) for key in ("number", "section", "channel"))
    info = contents(k)[0][q][0]
    stamp = read(info)
    change = float(r["corrected_sum_ppm"])*1.e-6*stamp.raw[stamp.body].sum()
    assert change > 0
    with fits.open(product(info)) as h:
        xy = np.array([h[2].header[x] for x in ("CRVAL1P", "CRVAL2P")])
    x, y = (stamp.xy[stamp.body]+xy).astype(int).T
    coeff = {int(b): c for a, b, c in np.loadtxt(table, delimiter=",") if int(a) == ch}
    assert len(coeff) == 3
    first = 1+4*((ch-1)//4)
    for h, f in channels(FRAMES[r["event"]], first):
        donor = h.header["CHANNEL"]
        if ch == donor:
            pos = WCS(h.header, naxis=2).all_world2pix([[info["image_ra"], info["image_dec"]]], 0)[0]
            assert np.linalg.norm(stamp.ax+xy-pos) < .4
            assert h.header["TSTART"] < float(r["bkjd"])
            continue
        high = max(np.maximum(h.data[y+i, x+j], 0).sum() for i in range(-2, 3) for j in range(-2, 3))
        assert np.isfinite(high)
        ratio = max(0., -coeff[donor])*high/change
        yield dict(number=k, event=r["event"], section=q, channel=ch, donor=donor, frame=FRAMES[r["event"]],
                   sha256=digest(f), coefficient_sha=digest(table), ffi_start=h.header["TSTART"],
                   checksum=h.verify_checksum(), coefficient=coeff[donor], excess_e_s=change,
                   max_donor_e_s=high, max_fraction_if_eclipsed=ratio,
                   column=stamp.ax[0]+xy[0], row=stamp.ax[1]+xy[1])


if __name__ == "__main__":
    paths()
    table = mast("kepler/fpc/kplr_2015111701_video_crosstalk_rec_src.csv")
    pixels = {**indexed("pixels"), **indexed("repeat_images")}
    results = []
    for event in FRAMES:
        results.extend(bound(pixels[event], table))
        print(event, sum(r["max_fraction_if_eclipsed"] for r in results if r["event"] == event), flush=True)
    write(OUT/"crosstalk.csv", results)

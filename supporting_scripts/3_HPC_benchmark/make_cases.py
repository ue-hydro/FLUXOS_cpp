#!/usr/bin/env python3
"""Refine a FLUXOS regular-mesh case to finer grids for scaling tests.

The base case folder must hold modset.json, the DEM (ESRI ASCII), the inflow
file and (if used) the water-level series. Each refinement factor k writes a
copy with a DEM k times finer (bilinear, NODATA kept), the stage-boundary
edge segments rescaled, and a shorter simulated time (the time step shrinks
with the cell size).

    python make_cases.py BASE_DIR OUT_DIR --factors 2 4 8 16 \
        --minutes 60 30 15 8 [--rain-mm-h 0]

Terrain detail is NOT added by refinement: the cases are for performance
and consistency tests, not for street-scale flood maps.
"""
import argparse
import json
import os
import shutil

import numpy as np


def read_asc(path):
    with open(path) as f:
        hdr = {}
        for _ in range(6):
            k, v = f.readline().split()[:2]
            hdr[k.lower()] = v
        z = np.loadtxt(f, dtype=np.float64)
    return hdr, z


def refine(z, nodata, k):
    valid = z != nodata
    zf = np.where(valid, z, np.nan)
    fill = np.nanmean(zf)
    zz = np.where(valid, z, fill)
    try:
        from scipy.ndimage import zoom
        zr = zoom(zz, k, order=1)
    except ImportError:  # nearest-neighbour fallback
        zr = np.kron(zz, np.ones((k, k)))
    vr = np.kron(valid, np.ones((k, k), dtype=bool))
    return np.where(vr, zr, nodata)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base")
    ap.add_argument("out")
    ap.add_argument("--factors", type=int, nargs="+", required=True)
    ap.add_argument("--minutes", type=float, nargs="+", required=True,
                    help="simulated minutes for each factor")
    ap.add_argument("--rain-mm-h", type=float, default=0.0,
                    help="add uniform rain (all tiles active: dense-compute test)")
    a = ap.parse_args()
    assert len(a.factors) == len(a.minutes)

    m0 = json.load(open(os.path.join(a.base, "modset.json")))
    hdr, z = read_asc(os.path.join(a.base, m0["DEM_FILE"]))
    nodata = float(hdr["nodata_value"])
    cs0 = float(hdr["cellsize"])
    q_max = 400.0

    for k, minutes in zip(a.factors, a.minutes):
        cs = cs0 / k
        tag = f"{cs:g}".replace(".", "p")
        d = os.path.join(a.out, f"alc{tag}" + ("_rain" if a.rain_mm_h > 0 else ""))
        os.makedirs(os.path.join(d, "out"), exist_ok=True)
        zr = refine(z, nodata, k)
        with open(os.path.join(d, "dem.asc"), "w") as f:
            f.write(f"ncols {zr.shape[1]}\nnrows {zr.shape[0]}\n"
                    f"xllcorner {hdr['xllcorner']}\nyllcorner {hdr['yllcorner']}\n"
                    f"cellsize {cs:g}\nNODATA_value {int(nodata)}\n")
            np.savetxt(f, zr, fmt="%.3f")
        dur = int(round(minutes * 60))
        m = json.loads(json.dumps(m0))
        m["COMMENT"] = f"benchmark {tag} m"
        m["DEM_FILE"] = "dem.asc"
        m["OUTPUT"]["OUTPUT_FOLDER"] = "out"
        m["OUTPUT"]["PRINT_STEP"] = max(60, dur // 2)
        wl = m.get("BOUNDARY_CONDITIONS", {}).get("WATER_LEVEL")
        if wl:
            segs = []
            for s in wl["EDGE"]:
                s = dict(s)
                if "FROM" in s:
                    s["FROM"] = (s["FROM"] - 1) * k + 1
                    s["TO"] = s["TO"] * k
                segs.append(s)
            wl["EDGE"] = segs
            shutil.copy(os.path.join(a.base, wl["FILENAME"]), d)
        lines = ["0,0,0"] + [f"{t},{q_max * min(1.0, t / 1800.0):.6g},0"
                             for t in range(0, dur + 1, 60)]
        open(os.path.join(d, "inflow.fluxos"), "w").write("\n".join(lines) + "\n")
        m["INFLOW_FILE"]["FILENAME"] = "inflow.fluxos"
        if a.rain_mm_h > 0:
            # METEO_FILE: header row, then time [s], rate [mm/day], concentration
            r = a.rain_mm_h * 24.0
            open(os.path.join(d, "rain.fluxos"), "w").write(
                f"0,0,0\n0,{r:g},0\n{dur},{r:g},0\n")
            m["METEO_FILE"] = "rain.fluxos"
        json.dump(m, open(os.path.join(d, "modset.json"), "w"), indent=2)
        print(f"{d}: {zr.shape[0]} x {zr.shape[1]} cells ({zr.size / 1e6:.1f} M), "
              f"{cs:g} m, {minutes:g} min simulated")


if __name__ == "__main__":
    main()

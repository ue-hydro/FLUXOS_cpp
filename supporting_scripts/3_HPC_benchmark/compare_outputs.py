#!/usr/bin/env python3
"""Compare two FLUXOS regular-mesh output folders (e.g. GPU vs CPU).

For every results file present in both: byte-identical or not, number of
wet cells in each, cells wet in only one, and max |difference| of z, h,
qx, qy over the common cells.

    python compare_outputs.py OUT_A OUT_B
"""
import glob
import os
import sys

import numpy as np


def load(path):
    a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    if a.size == 0:
        return {}
    keys = (a[:, 0].astype(np.int64) << 32) + a[:, 1].astype(np.int64)
    return dict(zip(keys.tolist(), a))


def main(da, db):
    files = sorted(glob.glob(os.path.join(da, "[0-9]*.txt")),
                   key=lambda p: int(os.path.basename(p)[:-4]))
    worst = 0.0
    for fa in files:
        b = os.path.basename(fa)
        fb = os.path.join(db, b)
        if not os.path.exists(fb):
            print(f"{b}: missing in {db}")
            continue
        if open(fa, "rb").read() == open(fb, "rb").read():
            print(f"{b}: byte-identical")
            continue
        A, B = load(fa), load(fb)
        common = A.keys() & B.keys()
        dz = max((abs(A[k][4] - B[k][4]) for k in common), default=0.0)
        dh = max((abs(A[k][5] - B[k][5]) for k in common), default=0.0)
        dq = max((max(abs(A[k][8] - B[k][8]), abs(A[k][9] - B[k][9])) for k in common), default=0.0)
        only = len(A.keys() ^ B.keys())
        worst = max(worst, dh)
        print(f"{b}: wet {len(A)} / {len(B)}, wet in one only {only}, "
              f"max|dz| {dz:.3e} m, max|dh| {dh:.3e} m, max|dq*dx| {dq:.3e} m3/s")
    print(f"WORST max|dh| = {worst:.3e} m")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

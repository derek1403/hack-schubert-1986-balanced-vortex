"""Rebuild hs86/data/yanai1973_marshall_islands.csv from Fig. 9 of Yanai, Esbensen and Chu (1973).

HS86 used the mean Marshall Islands sounding of Yanai et al. (1973) but did not tabulate it.
Yanai et al. give no table either, but their Fig. 9 (p. 619) shows the mean dry static energy
s(p) = cp T + g z.  Along the sounding (hydrostatic) ds = cp Pi dtheta, so theta(p) follows from
s(p) alone.  The paper is (c) AMS and is not distributed here; download it
(https://doi.org/10.1175/1520-0469(1973)030<0611:DOBPOT>2.0.CO;2) and run

  python tools/digitize_yanai_fig9.py path/to/Yanai1973.pdf [--check]

Steps: render p. 619 at 400 dpi (pdftoppm) -> crop Fig. 9 -> read the s curve row by row
(leftmost curve; the label "s~" next to it and the reference line at 80 cal/g are masked) ->
theta on the model's 1-km pseudo-height levels.  The data end at 129 mb (13.6 km); above that
the N^2 of Jordan (1958) is used.  theta_pe = one vertical 1-2-1 pass of the half-level N^2
(the unsmoothed profile has N^2 = 0.5e-4 s^-2 at 10-11 km, where s and h merge in the figure,
and the nonlinear PE model becomes statically unstable there).

The pixel calibration below is for the AMS journals-archive scan of the paper.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import median_filter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
from hs86 import common as C                                     # noqa: E402

CSV = os.path.join(ROOT, "hs86", "data", "yanai1973_marshall_islands.csv")
CAL = 4.1868e3                     # J/kg per cal/g
CROP = (slice(300, 1350), slice(200, 1600))     # Fig. 9 on p. 619 rendered at 400 dpi
X75, PX_PER_CAL = 463.0, 42.8      # 75 cal/g at x = 463 px (in the crop)
Y1000, Y100 = 932.0, 155.0         # p linear: 1000 mb at y = 932, 100 mb at y = 155
LABEL_BOX = (slice(578, 624), slice(468, 498))  # the label "s~" right next to the curve at ~600 mb
ZL = np.arange(16) * 1000.0        # model theta levels (pseudo-height, m)


def render(pdf):
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdftoppm", "-f", "9", "-l", "9", "-r", "400", "-png", pdf, os.path.join(tmp, "p")],
                       check=True)
        f = [x for x in os.listdir(tmp) if x.endswith(".png")][0]
        return plt.imread(os.path.join(tmp, f))[CROP][..., :3].mean(2)


def digitise_s(gray):
    dark = gray < 0.5
    dark[LABEL_BOX] = False
    p, s = [], []
    for y in range(910, 178, -2):                               # 975 ... 125 mb
        xs = np.nonzero(dark[y - 1:y + 2, 260:1000].any(0))[0] + 260
        if not len(xs):
            continue
        cand = []
        for r in np.split(xs, np.nonzero(np.diff(xs) > 1)[0] + 1):
            v = 75 + (r.mean() - X75) / PX_PER_CAL
            if v < 71.8 or (79.8 < v < 80.06 and len(r) <= 5):  # axis ticks; reference line at 80
                continue
            cand.append(v)
        if cand:
            p.append(1000 - (Y1000 - y) / (Y1000 - Y100) * 900)
            s.append(min(cand))                                 # s is the leftmost curve
    p, s = np.array(p), np.array(s)
    ok = np.abs(s - median_filter(s, size=15, mode="nearest")) < 0.12
    p, s = p[ok], s[ok]
    s = np.convolve(np.pad(s, 2, mode="edge"), np.ones(5) / 5, mode="valid")   # line width ~0.16 cal/g
    return p, s


def theta_levels(p_mb, s_cal):
    o = np.argsort(p_mb)[::-1]
    p, s = p_mb[o] * 100.0, s_cal[o] * CAL
    pi = (p / C.P0) ** C.KAPPA
    th = np.empty_like(s)
    th[0] = s[0] / C.CP / pi[0]
    for i in range(1, len(s)):
        th[i] = th[i - 1] + (s[i] - s[i - 1]) / (C.CP * 0.5 * (pi[i] + pi[i - 1]))
    z = C.z_of_p(p)
    thl = np.interp(ZL, z, th)
    sb = (th[5] - th[0]) / (z[5] - z[0])
    st = (th[-1] - th[-8]) / (z[-1] - z[-8])
    thl = np.where(ZL < z[0], th[0] + sb * (ZL - z[0]), thl)
    thl = np.where(ZL > z[-1], th[-1] + st * (ZL - z[-1]), thl)
    return thl, z[-1]


def main(pdf, check=False):
    p, s = digitise_s(render(pdf))
    thl, ztop = theta_levels(p, s)
    zh = ZL[:-1] + 500.0
    n2 = C.G / C.THETA0 * np.diff(thl) / 1000.0
    C.set_sounding("jordan")
    n2j = C.base_rhoq()
    n2t = np.where(zh > ztop, n2j, n2)                          # Jordan N^2 above the data
    i = np.argmax(zh > ztop)
    f = (zh[i] + 500.0 - ztop) / 1000.0
    if 0 < f < 1:                                               # layer straddling the data top
        n2t[i] = (1 - f) * n2[i] + f * n2j[i]
    n2s = n2t.copy()
    n2s[1:-1] = 0.25 * n2t[:-2] + 0.5 * n2t[1:-1] + 0.25 * n2t[2:]
    to_th = lambda n: thl[0] + np.concatenate([[0.0], np.cumsum(n * 1000.0 * C.THETA0 / C.G)])  # noqa: E731
    th, th_pe = to_th(n2t), to_th(n2s)
    if check:
        ref = np.loadtxt(CSV, delimiter=",")
        print("max |theta - CSV|   =", np.abs(th - ref[:, 1]).max().round(4), "K")
        print("max |theta_pe - CSV| =", np.abs(th_pe - ref[:, 2]).max().round(4), "K")
        return
    header = open(CSV).read().split("\n0.0")[0].replace("# ", "").rstrip("\n")
    np.savetxt(CSV, np.c_[ZL / 1e3, th, th_pe], fmt=["%.1f", "%.4f", "%.4f"], delimiter=",", header=header)
    print("wrote", CSV)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--check"]
    if len(args) != 1:
        sys.exit(__doc__)
    main(args[0], check="--check" in sys.argv)

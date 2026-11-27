"""Drawing helpers for the black-and-white, paper-style versions of HS86 Figs. 4, 5, 7, 8
(used by make_paperstyle_figures.py).

* v is rebuilt from PCHIP of the absolute angular momentum M = f R^2/2 through the exact cell edges
  (C1 in r, exact at the nodes); eta by PCHIP in r through the cell centres; both PCHIP in z.
* SMOOTH: passes of a vertical 1-2-1 filter on the level values (the figures use 1).
* THIN_MM: 'intermediate contour' rule -- eta lines that are not multiples of 2 % are omitted
  where they would be closer than THIN_MM on the page (multiples of 2 % always drawn).
* Labels are upright and placed at the label positions of the original figures
  (nearest point of our contour of that level); the frame is deliberately modern
  (outward major ticks only) so our panels cannot be mistaken for the scans.
"""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_figures as MF                                       # noqa: E402 (style, z_of_p, F0)
import matplotlib.pyplot as plt                                 # noqa: E402
from matplotlib.ticker import MultipleLocator                   # noqa: E402
from scipy.interpolate import PchipInterpolator                 # noqa: E402

warnings.filterwarnings("ignore", message="No contour levels were found")
plt.rcParams.update({"axes.spines.top": True, "axes.spines.right": True, "font.size": 10})
HOURS = (72, 96, 120)
P_TICKS = [1000, 800, 600, 500, 400, 300, 200, 100]
K = "k"


def frame(ax):
    ax.set_xlim(0, 250); ax.set_ylim(0, 15)
    # modern frame on purpose (paper: inward major + minor ticks on all sides):
    # outward major ticks only, so our panels are never mistaken for the scan
    ax.xaxis.set_major_locator(MultipleLocator(50))
    ax.yaxis.set_major_locator(MultipleLocator(2))
    ax.minorticks_off()
    ax.tick_params(which="major", direction="out", length=5, top=False, color=K)
    ax.set_xlabel("r (km)"); ax.set_ylabel("z (km)", rotation=0, labelpad=10)
    for s in ax.spines.values():
        s.set_color(K)
    ax2 = ax.twinx()
    ax2.set_ylim(0, 15)
    ax2.set_yticks(MF.z_of_p(np.array(P_TICKS) * 100.0) / 1e3)
    ax2.set_yticklabels([str(p) for p in P_TICKS])
    ax2.minorticks_off()
    ax2.tick_params(direction="out", length=5, color=K)
    ax2.set_ylabel("p (hPa)", rotation=0, labelpad=14)


DASH = (0, (8, 6))   # long dashes, wide gaps (like the paper)


# label anchors measured on the paper scan (paper_orig/fig05.png, pixel -> r, z):
# {hour: {level: (r km, z km)}}; each label goes to the nearest point of OUR contour of that level
V_LABEL_AT = {72: {0: (123, 9.6), 8: (99, 3.1)},
              96: {0: (100, 10.7), 8: (77, 6.9), 16: (40, 3.6)},
              120: {0: (135, 10.6), 8: (107, 7.1), 16: (70, 5.6), 24: (32, 4.7)}}
ETA_LABEL_AT = {72: {0: (117, 12.3), 1: (79, 9.9)},
                96: {0: (117, 12.6), 2: (41, 9.5), 4: (6, 8.6)},
                120: {0: (117, 12.7), 2: (46, 9.5), 4: (29, 6.3), 6: (10, 6.3)}}


THIN_MM = 0.0       # --thin 0.8: drop intermediate eta contours where they would be < 0.8 mm apart


def spacing_mm(ax, X, Z, F, interval):
    """Distance (mm on the page) between neighbouring contours `interval` apart, from |grad F|."""
    bb = ax.get_window_extent()
    fig = ax.figure
    mm_x = bb.width / fig.dpi * 25.4 / (ax.get_xlim()[1] - ax.get_xlim()[0])     # mm per km in r
    mm_z = bb.height / fig.dpi * 25.4 / (ax.get_ylim()[1] - ax.get_ylim()[0])    # mm per km in z
    gx = np.gradient(F, X[:, 0], axis=0) / mm_x
    gz = np.gradient(F, Z[0], axis=1) / mm_z
    return interval / np.maximum(np.hypot(gx, gz), 1e-12)


def thinned_contours(ax, X, Z, F, lev, step):
    """Cartographic 'intermediate contour' rule.

    Multiples of 2 (the labelled levels) are always drawn.  Odd integers are drawn only where
    lines 1 apart would be at least THIN_MM apart on the page; half-integers only where lines
    0.5 apart would be.  Elsewhere the full interval `step` is kept.
    """
    major = [l for l in lev if abs(l / 2 - round(l / 2)) < 1e-6]
    odd = [l for l in lev if abs(l - round(l)) < 1e-6 and l not in major]
    half = [l for l in lev if abs(l - round(l)) > 1e-6]
    for levs, base in ((major, None), (odd, 1.0), (half, 0.5)):
        if not levs:
            continue
        G = F if base is None else np.where(spacing_mm(ax, X, Z, F, base) < THIN_MM, np.nan, F)
        ax.contour(X, Z, G, levels=levs, colors=K, linewidths=0.7,
                   linestyles=[DASH if l < 0 else "-" for l in levs])
    return ax.contour(X, Z, F, levels=lev, colors="none", linewidths=0)   # all levels, for labels only


def lines(ax, X, Z, F, step, lo, hi, label_every, at=None, thin=False):
    lev = np.arange(lo, hi + step / 2, step)
    lev = lev[np.abs(lev) > 1e-9]
    if thin and THIN_MM > 0:
        cs = thinned_contours(ax, X, Z, F, lev, step)
    else:
        cs = ax.contour(X, Z, F, levels=lev, colors=K, linewidths=0.7,
                        linestyles=[DASH if l < 0 else "-" for l in lev])
    c0 = ax.contour(X, Z, F, levels=[0], colors=K, linewidths=2.0)
    lab = [l for l in cs.levels if l > 0 and abs(l / label_every - round(l / label_every)) < 1e-6]
    if at:                                   # manual anchors: nearest point on that level's line
        for lev_, (x0, z0) in (at.items() if isinstance(at, dict) else at):
            segs = (c0 if lev_ == 0 else cs).allsegs
            segs = segs[0] if lev_ == 0 else segs[int(np.argmin(np.abs(cs.levels - lev_)))]
            segs = [np.asarray(sg).reshape(-1, 2) for sg in segs if np.size(sg)]
            if not segs:                     # level absent (e.g. masked or above --eta-max)
                continue
            pts = np.concatenate(segs)
            xr = ax.get_xlim()[1] - ax.get_xlim()[0] if ax.get_xlim()[1] > 1 else 250.0
            k = np.argmin(((pts[:, 0] - x0) / xr) ** 2 + ((pts[:, 1] - z0) / 15.0) ** 2)
            ax.text(pts[k, 0], pts[k, 1], f"{lev_:g}", fontsize=LABEL_FS, ha="center", va="center",
                    zorder=5, bbox=dict(fc="white", ec="none", pad=0.5))
        return
    upright(ax.clabel(cs, levels=lab, fmt="%g", fontsize=LABEL_FS, inline=False))
    upright(ax.clabel(c0, fmt="%g", fontsize=LABEL_FS, inline=False))


LABEL_FS = 12


def upright(texts):
    """Paper style: horizontal labels on a white patch that hides the line beneath them."""
    for t in texts:
        t.set_rotation(0)
        t.set_bbox(dict(fc="white", ec="none", pad=0.5))
        t.set_zorder(5)


Z_FINE = np.linspace(0.0, 15.0, 301)


def fine(X, Z, F):
    """Monotone (PCHIP) interpolation in z onto a 50 m grid, r <= 260 km, r = 0 masked.

    The model has 13 (v) / 16 (eta) levels; linear interpolation between them puts kinks
    in every contour where it crosses a level. PCHIP adds no new extrema.
    """
    keep = (X[:, 0] > 0.5) & (X[:, 0] <= RMAX_KM)
    x, z, f = X[keep, 0], Z[0], F[keep].copy()
    # outermost few km of a level can lie beyond its last cell (wide domains): carry the last value
    for j in range(f.shape[1]):
        col = f[:, j]
        ok = np.isfinite(col)
        if ok.any() and not ok.all():
            idx = np.maximum.accumulate(np.where(ok, np.arange(len(col)), 0))
            col[:] = col[idx]
            col[~np.isfinite(col)] = col[ok][0]
    G = PchipInterpolator(z, f, axis=1, extrapolate=False)(Z_FINE)
    Xf, Zf = np.meshgrid(x, Z_FINE, indexing="ij")
    return Xf, Zf, G


RMAX_KM = 260.0     # display range kept by fine(); other figures may widen it together with R_FINE
R_FINE = np.linspace(0.0, 260.0e3, 521)
SMOOTH = 0          # passes of a vertical 1-2-1 filter on the level values (0 = raw model output)


def smooth_z(F, n):
    """n passes of a 1-2-1 filter along axis 1 (levels); top and bottom level kept fixed."""
    F = F.copy()
    for _ in range(n):
        F[:, 1:-1] = 0.25 * F[:, :-2] + 0.5 * F[:, 1:-1] + 0.25 * F[:, 2:]
    return F


def smooth_v(d, hour):
    """v from PCHIP of M(r) = f R^2 / 2 through the exact cell-edge nodes of each level.

    Same nodes as MF.bal_v, but C1 in r instead of piecewise-constant zeta, so contours
    have no jogs at cell edges. Extended to z = 0 / 15 km like MF.bal_v.
    """
    n = int(round(hour))
    r = d["snap_r"][n].astype(float)
    R = d["R"][:r.shape[0]]
    M = 0.5 * MF.F0 * R ** 2
    V = []
    for j in range(r.shape[1]):
        rj = np.maximum.accumulate(r[:, j]) + np.arange(r.shape[0]) * 1e-3   # q-clipped cells can cross
        m = PchipInterpolator(rj, M, extrapolate=False)(R_FINE)
        V.append(np.where(R_FINE > 0, m / np.maximum(R_FINE, 1.0) - 0.5 * MF.F0 * R_FINE, 0.0))
    V = smooth_z(np.stack(V, axis=1), SMOOTH)
    V = np.concatenate([V[:, :1], V, V[:, -1:]], axis=1)
    Z = np.concatenate([[0.0], d["zh"] / 1e3, [d["z"][-1] / 1e3]])
    return np.meshgrid(R_FINE / 1e3, Z, indexing="ij") + [V]


def smooth_eta(d, hour):
    """eta (%) by PCHIP in r through the cell-centre values of each level (r = 0 gets the first value)."""
    n = int(round(hour))
    rth, eta = d["snap_r_th"][n].astype(float), 100 * d["snap_eta"][n]
    mono = lambda x: np.maximum.accumulate(x) + np.arange(len(x)) * 1e-3     # noqa: E731  (crossing cells)
    E = np.stack([PchipInterpolator(mono(np.concatenate([[0.0], rth[:, j]])), np.concatenate([eta[:1, j], eta[:, j]]),
                                    extrapolate=False)(R_FINE) for j in range(rth.shape[1])], axis=1)
    E = smooth_z(E, SMOOTH)
    return np.meshgrid(R_FINE / 1e3, d["z"] / 1e3, indexing="ij") + [E]


def draw(fig, axs, d):
    for k, h in enumerate(HOURS):
        X, Z, V = fine(*smooth_v(d, h))
        lines(axs[k, 0], X, Z, V, 2.0, -20, 60, 8, at=V_LABEL_AT[h])
        X, Z, E = fine(*smooth_eta(d, h))
        lines(axs[k, 1], X, Z, E, 0.5, -5, 30, 2, at=ETA_LABEL_AT[h], thin=True)
        for a in axs[k]:
            frame(a)

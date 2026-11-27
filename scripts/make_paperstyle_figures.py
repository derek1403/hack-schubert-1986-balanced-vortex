"""HS86 Figs. 4, 5, 7, 8 redrawn in the paper's black-and-white style.

  python scripts/make_paperstyle_figures.py [4 5 7 8] [--sounding yanai|jordan] [--smooth N]
      -> output/<sounding>/paperstyle/figNN_ours.png
      -> output/<sounding>/paperstyle/figNN_compare_paper_vs_ours.png   (only if paper_figs/figNN.png
         exists: crop it from your own copy of the paper with scripts/crop_paper_figs.py)

Drawing rules (scripts/paperstyle.py): v from PCHIP of M, PCHIP in z, one vertical 1-2-1 pass,
upright labels placed at the paper's label positions, modern frame; Figs. 5 and 8 omit
intermediate eta contours where they would be closer than 0.8 mm.
"""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import paperstyle as P                                             # noqa: E402  (also imports make_figures)
import matplotlib.pyplot as plt                                    # noqa: E402
from matplotlib.ticker import MultipleLocator                     # noqa: E402
from scipy.interpolate import PchipInterpolator                   # noqa: E402
from hs86.common import Heating, DAY, CP, rho_of_z, z_of_p         # noqa: E402

warnings.filterwarnings("ignore")
SND = "yanai"                                                      # set in main
DATA = OUT = None
ORIG = os.path.join(ROOT, "paper_figs")
K = "k"
P.SMOOTH = 1        # vertical 1-2-1 passes; --smooth N (N != 1 adds _smoothN to the file names)
P_TICKS = [1000, 800, 600, 500, 400, 300, 200, 100]
SOUNDING_TEXT = {"yanai": "Marshall Is. sounding of Yanai et al. 1973", "jordan": "Jordan 1958 sounding"}


def load(name):
    return dict(np.load(os.path.join(DATA, f"{name}.npz"), allow_pickle=True))


def set_range(rmax_km):
    P.RMAX_KM = rmax_km + 10.0
    P.R_FINE = np.linspace(0.0, (rmax_km + 10.0) * 1e3, int(2 * (rmax_km + 10)) + 1)


def frame(ax, rmax, xstep, xlabel="r (km)"):
    """Modern frame (outward major ticks only), as in Fig. 5."""
    ax.set_xlim(0, rmax); ax.set_ylim(0, 15)
    ax.xaxis.set_major_locator(MultipleLocator(xstep)); ax.yaxis.set_major_locator(MultipleLocator(2))
    ax.minorticks_off()
    ax.tick_params(which="major", direction="out", length=5, top=False, color=K)
    ax.set_xlabel(xlabel); ax.set_ylabel("z (km)", rotation=0, labelpad=10)
    for s in ax.spines.values():
        s.set_color(K)
    p_axis(ax)


def p_axis(ax):
    ax2 = ax.twinx()
    ax2.set_ylim(0, 15)
    ax2.set_yticks(z_of_p(np.array(P_TICKS) * 100.0) / 1e3)
    ax2.set_yticklabels([str(p) for p in P_TICKS])
    ax2.minorticks_off()
    ax2.tick_params(direction="out", length=5, color=K)
    ax2.set_ylabel("p (hPa)", rotation=0, labelpad=14)


def caption(fig, text, y=0.02):
    fig.text(0.06, y, text, fontsize=9, va="bottom")


def tag():
    return "" if P.SMOOTH == 1 else f"_smooth{P.SMOOTH}"


def smooth_note():
    return {0: "No vertical smoothing.", 1: "Vertical 1-2-1 filter applied once to the level values."}.get(
        P.SMOOTH, f"Vertical 1-2-1 filter applied {P.SMOOTH} times to the level values.")


def compare(num, ours_png, title):
    src = os.path.join(ORIG, f"fig{num:02d}.png")
    if not os.path.exists(src):
        print(f"  (no {os.path.relpath(src, ROOT)}: comparison for Fig. {num} skipped)")
        return
    img = plt.imread(src)
    ours = plt.imread(ours_png)
    h = max(img.shape[0] / img.shape[1], ours.shape[0] / ours.shape[1])
    fig, axs = plt.subplots(1, 2, figsize=(22, 11 * h + 0.8))
    fig.subplots_adjust(wspace=0.02, left=0.005, right=0.995, top=0.94, bottom=0.005)
    for a, im, t in zip(axs, (img, ours), (f"HS86 original Fig. {num}", title)):
        a.imshow(im); a.axis("off"); a.set_title(t, fontsize=14)
    out = os.path.join(OUT, f"fig{num:02d}_compare_paper_vs_ours{tag()}.png")
    fig.savefig(out, dpi=110, facecolor="white")
    plt.close(fig)
    print("wrote", out)


# --------------------------------------------------------------------------------- Fig. 4
# label positions read off paper_orig/fig04.png (pixel -> r, z)
F4_V = {24: [(-2, (442, 11.6)), (0, (495, 6.15)), (2, (200, 1.7))],
        48: [(-4, (526, 11.75)), (-2, (457, 9.1)), (0, (516, 6.3)), (2, (337, 2.8)), (4, (194, 2.1))],
        72: [(-6, (410, 10.8)), (-4, (389, 9.8)), (-2, (373, 8.4)), (0, (326, 6.45)), (2, (284, 4.4)),
             (4, (232, 3.3)), (6, (185, 3.0)), (8, (133, 2.25)), (10, (53, 2.25))]}
F4_E = {24: [(0, (462, 13.0)), (0, (800, 11.2)), (0.5, (122, 9.8))],
        48: [(0, (462, 12.95)), (0, (800, 11.15)), (0.5, (342, 9.9))],
        72: [(0, (519, 12.9)), (0, (800, 11.1)), (1.0, (132, 9.0)), (0.5, (447, 10.0))]}


def fig04():
    set_range(1000)
    d = load("B500")
    fig, axs = plt.subplots(3, 2, figsize=(12, 10.5))
    fig.subplots_adjust(wspace=0.42, hspace=0.38, left=0.06, right=0.925, top=0.95, bottom=0.13)
    for k, h in enumerate((24, 48, 72)):
        X, Z, V = P.fine(*P.smooth_v(d, h))
        P.lines(axs[k, 0], X, Z, V, 1.0, -20, 60, 2, at=F4_V[h])
        X, Z, E = P.fine(*P.smooth_eta(d, h))
        P.lines(axs[k, 1], X, Z, E, 0.1, -2, 10, 0.5, at=F4_E[h])
        for a in axs[k]:
            frame(a, 1000, 200)
    caption(fig, "Fig. 4 (our reproduction, balanced model B500, " + SOUNDING_TEXT[SND] + ").\n"
            "Tangential momentum (left) and dynamic efficiency factor η(r, z) (right) for r = 0-1000 km at 24, 48 and "
            "72 h (top to bottom).\nContour interval 1 m s$^{-1}$ for v and 0.1 % for η; zero line thick, negative "
            "values dashed. " + smooth_note())
    out = os.path.join(OUT, f"fig04_ours{tag()}.png")
    fig.savefig(out, dpi=150, facecolor="white"); plt.close(fig); print("wrote", out)
    compare(4, out, f"our reproduction (balanced model B500, {SOUNDING_TEXT[SND]})")


# --------------------------------------------------------------------------------- Fig. 8
F8_V = [[(-4, (209, 12.5)), (0, (164, 10.75)), (4, (110, 9.35)), (8, (135, 7.0)), (12, (104, 3.25))],
        [(-4, (218, 11.25)), (0, (191, 8.1)), (4, (164, 5.0)), (8, (136, 3.0)), (12, (100, 1.8))],
        [(-4, (222, 11.0)), (0, (160, 6.45)), (4, (139, 4.0)), (8, (120, 2.8)), (12, (84, 1.7))]]
F8_E = [[(0, (150, 13.0)), (1, (132, 11.1)), (5, (21, 9.7)), (4, (35, 9.5)), (3, (60, 9.1)), (2, (95, 8.7)),
         (1, (125, 6.05))],
        [(0, (116, 12.65)), (1, (101, 10.1)), (2, (29, 8.0))],
        [(0, (131, 12.0)), (1, (73, 4.15)), (2, (28, 3.9))]]
PAPER_T15 = {"B400": 120, "B500": 84, "B600": 60}


def fig08():
    set_range(250)
    P.THIN_MM = 0.8
    fig, axs = plt.subplots(3, 2, figsize=(12, 10.5))
    fig.subplots_adjust(wspace=0.42, hspace=0.38, left=0.06, right=0.925, top=0.95, bottom=0.13)
    times = []
    for k, key in enumerate(("B400", "B500", "B600")):
        d = load(key)
        h = int(round(d["t"][np.argmax(d["vmax"] >= 15.0)] / 3600))
        times.append(f"{key[1:]} hPa: {h} h (paper {PAPER_T15[key]} h)")
        X, Z, V = P.fine(*P.smooth_v(d, h))
        P.lines(axs[k, 0], X, Z, V, 2.0, -20, 60, 4, at=F8_V[k])
        X, Z, E = P.fine(*P.smooth_eta(d, h))
        P.lines(axs[k, 1], X, Z, E, 0.5, -5, 30, 1, at=F8_E[k], thin=True)
        for a in axs[k]:
            frame(a, 250, 50)
    caption(fig, "Fig. 8 (our reproduction, " + SOUNDING_TEXT[SND] + "). Tangential wind (left) and η(r, z) (right) when the "
            "low-level v$_{max}$ first reaches 15 m s$^{-1}$:\n" + "; ".join(times) + " (top to bottom).\n"
            "Contour interval 2 m s$^{-1}$ for v and 0.5 % for η; zero line thick, negative values dashed.\n"
            "Where η contours would be closer than 0.8 mm, intermediate lines are omitted (every 2 % always drawn). "
            + smooth_note())
    out = os.path.join(OUT, f"fig08_ours{tag()}.png")
    fig.savefig(out, dpi=150, facecolor="white"); plt.close(fig); print("wrote", out)
    P.THIN_MM = 0.0
    compare(8, out, f"our reproduction ({SOUNDING_TEXT[SND]})")


# --------------------------------------------------------------------------------- Fig. 5
def fig05():
    set_range(250)
    P.THIN_MM = 0.8
    d = load("B500")
    fig, axs = plt.subplots(3, 2, figsize=(12, 10.5))
    fig.subplots_adjust(wspace=0.42, hspace=0.38, left=0.06, right=0.925, top=0.95, bottom=0.15)
    P.draw(fig, axs, d)                       # 72/96/120 h, label positions of the paper (paperstyle.py)
    caption(fig, "Fig. 5 (our reproduction, balanced model B500, " + SOUNDING_TEXT[SND] + ").\n"
            "Tangential momentum (left) and dynamic efficiency factor η(r, z) (right) for r = 0-250 km at 72, 96 "
            "and 120 h (top to bottom).\nContour interval 2 m s$^{-1}$ for v and 0.5 % for η; zero line thick, "
            "negative values dashed.\nWhere η contours would be closer than 0.8 mm, intermediate lines are omitted "
            "(every 2 % always drawn). " + smooth_note())
    out = os.path.join(OUT, f"fig05_ours{tag()}.png")
    fig.savefig(out, dpi=150, facecolor="white"); plt.close(fig); print("wrote", out)
    P.THIN_MM = 0.0
    compare(5, out, f"our reproduction (balanced model B500, {SOUNDING_TEXT[SND]})")


# --------------------------------------------------------------------------------- Fig. 7
STYLE = {24: dict(ls="-", lw=0.9), 48: dict(ls=(0, (6, 4)), lw=1.3), 72: dict(ls=(0, (1, 2.5)), lw=1.4),
         96: dict(ls=(0, (7, 3, 1.5, 3)), lw=1.3), 120: dict(ls=(0, (9, 4)), lw=2.6)}


def fig07():
    fig, axs = plt.subplots(3, 2, figsize=(9.5, 17))
    fig.subplots_adjust(wspace=0.12, hspace=0.32, left=0.08, right=0.88, top=0.96, bottom=0.08)
    zf = np.linspace(0, 15, 301)
    for row, key in enumerate(("B400", "B500", "B600")):
        d = load(key)
        heat = Heating(int(key[1:]))
        z = d["z"] / 1e3
        a, b = axs[row]
        # heating on a top axis (deg C / day), as in the paper
        top = a.twiny()
        top.plot(heat.qcp(0.0, zf * 1e3) * DAY, zf, "k-", lw=2.6)
        top.set_xlim(0, 20); top.xaxis.set_major_locator(MultipleLocator(2))
        top.set_xlabel("Q/c$_p$ (°C day$^{-1}$)")
        top.tick_params(direction="out", length=5, color=K)
        q_rho = CP * heat.qcp(0.0, d["z"]) * rho_of_z(d["z"]) * 1e5
        for hr, st in STYLE.items():
            eta0 = 100 * d["snap_eta"][hr][0]
            for ax, prof in ((a, eta0), (b, eta0 / 100 * q_rho)):
                ax.plot(PchipInterpolator(z, prof)(zf), zf, color=K, **st, label=f"{hr} h")
        a.set_xlim(-0.3, 10); a.xaxis.set_major_locator(MultipleLocator(1)); a.set_xlabel("η (%)")
        b.set_xlim(-30, 1000); b.xaxis.set_major_locator(MultipleLocator(200)); b.set_xlabel("ηQρ (10$^{-5}$ J m$^{-3}$ s$^{-1}$)")
        for ax in (a, b):
            ax.axvline(0, color=K, lw=0.6)
            ax.set_ylim(0, 15); ax.yaxis.set_major_locator(MultipleLocator(1))
            ax.minorticks_off(); ax.tick_params(direction="out", length=5, top=False, color=K)
        a.set_ylabel("z (km)", rotation=0, labelpad=10)
        b.set_yticklabels([])
        p_axis(b)
    axs[0, 0].legend(loc="lower right", fontsize=8, handlelength=4, frameon=False)
    caption(fig, "Fig. 7 (our reproduction, " + SOUNDING_TEXT[SND] + "). Left: heating Q(0, z)/c$_p$ (heavy solid, top axis) and\n"
            "η(0, z); right: ηQρ, at 24 (solid), 48 (dashed), 72 (dotted), 96 (dash-dotted) and 120 h (heavy dashed).\n"
            "Rows: maximum heating at 400, 500, 600 hPa. Curves leaving the panel are clipped, as in the paper.",
            y=0.01)
    out = os.path.join(OUT, f"fig07_ours{tag()}.png")
    fig.savefig(out, dpi=150, facecolor="white"); plt.close(fig); print("wrote", out)
    compare(7, out, f"our reproduction ({SOUNDING_TEXT[SND]})")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("figs", nargs="*", default=["4", "5", "7", "8"])
    ap.add_argument("--sounding", default="yanai", choices=["yanai", "jordan"])
    ap.add_argument("--smooth", type=int, default=1)
    a = ap.parse_args()
    SND, P.SMOOTH = a.sounding, a.smooth
    DATA = os.path.join(ROOT, "output", SND, "data")
    OUT = os.path.join(ROOT, "output", SND, "paperstyle")
    os.makedirs(OUT, exist_ok=True)
    for w in a.figs:
        {"4": fig04, "5": fig05, "7": fig07, "8": fig08}[w]()

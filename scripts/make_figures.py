"""Colour versions of Figs. 1-12 of Hack & Schubert (1986) + auxiliary figures.

  python scripts/make_figures.py [--sounding yanai|jordan] [fig01 aux06 ...]
      (after run_experiments.py)  ->  output/<sounding>/figs/figNN.png, auxNN_*.png
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, BoundaryNorm, TwoSlopeNorm, LogNorm  # noqa: E402
from scipy.interpolate import PchipInterpolator                  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
from hs86 import common as C                                     # noqa: E402
from hs86.common import (Heating, z_of_p, p_of_z, rho_of_z, theta_bar, n2_bar,  # noqa: E402
                         horizontal, q1_profile, vertical_modes, DAY, CP, F0)

SOUNDING = "yanai"                                               # set in main
SND_LABEL = {"yanai": "Yanai (1973) sounding", "jordan": "Jordan (1958) sounding"}
DATA = os.path.join(ROOT, "output", SOUNDING, "data")
FIGS = os.path.join(ROOT, "output", SOUNDING, "figs")

# ------------------------------------------------------------------ style
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e6e5e0", "#fcfcfb"
COL = {"B400": "#2a78d6", "B500": "#eb6834", "B600": "#1baf7a",      # categorical slots 1-3
       "R100": "#6250d6", "R150": "#e87ba4", "R200": "#008300",
       "lin": INK2, "nl": "#eb6834"}
LS = {"B400": ":", "B500": "-", "B600": "--", "R100": "--", "R150": "-.", "R200": ":", "lin": "--", "nl": "-"}
NAME = {"B400": "400 hPa peak", "B500": "500 hPa peak", "B600": "600 hPa peak",
        "R100": "ring r0 = 100 km", "R150": "ring r0 = 150 km", "R200": "ring r0 = 200 km",
        "lin": "linear PE", "nl": "nonlinear PE"}
MODE_COL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
TIME_COL = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b"]  # 24 ... 120 h, blue ramp
CM_DIV = LinearSegmentedColormap.from_list(
    "div", ["#0d366b", "#2a78d6", "#9ec5f4", "#f0efec", "#f4b8b0", "#e34948", "#7c1514"])
CM_ETA_NEG = ["#3b2c8f", "#6250d6", "#9d93e6", "#c9c2f2", "#e4e0f7"]
CM_ETA_POS = ["#fbe3d6", "#f9cdb6", "#f6b391", "#f29a72", "#ee8050", "#eb6834",
              "#d2551f", "#b8481c", "#9a3b14", "#7a2a0a", "#5a1e06"]
CM_HEAT = LinearSegmentedColormap.from_list("heat", [SURF, "#f9cdb6", "#f29a72", "#eb6834", "#b8481c", "#7a2a0a"])
CM_SPD = LinearSegmentedColormap.from_list("spd", [SURF, "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
CM_R = LinearSegmentedColormap.from_list("rr", ["#9ec5f4", "#2a78d6", "#0d366b"])

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "axes.edgecolor": INK2,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.grid": False, "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 2.0,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.dpi": 150,
    "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
})
P_TICKS = [1000, 800, 600, 500, 400, 300, 200, 100]


def load(name):
    d = dict(np.load(os.path.join(DATA, f"{name}.npz"), allow_pickle=True))
    if "snap_u" in d:                     # PE: u was saved on the first 300 faces
        d["rf"] = d["rf"][:d["snap_u"].shape[1]]
    return d


def save(fig, name):
    path = os.path.join(FIGS, name)
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", name)


def p_axis(ax, label=True):
    ax2 = ax.twinx()
    ax2.set_ylim(ax.get_ylim())
    ax2.set_yticks(z_of_p(np.array(P_TICKS) * 100.0) / 1e3)
    ax2.set_yticklabels([str(p) for p in P_TICKS] if label else [])
    if label:
        ax2.set_ylabel("p (hPa)", color=INK2)
    ax2.spines["right"].set_visible(True)
    ax2.tick_params(colors=INK2)
    return ax2


def end_label(ax, x, y, text, color, dx=2, dy=0):
    ax.annotate(text, (x[-1], y[-1]), xytext=(dx, dy), textcoords="offset points",
                color=INK, fontsize=8, va="center",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=color, lw=1.0))


def end_labels(ax, items, gap=11.0):
    """items: (x, y, text, color).  End labels pushed apart so that they never overlap (gap in points)."""
    ax.figure.canvas.draw()
    to_pt = lambda y: ax.transData.transform((0, y))[1] * 72.0 / ax.figure.dpi
    items = sorted(items, key=lambda it: it[1][-1])
    want = [to_pt(it[1][-1]) for it in items]
    pos = list(want)
    for k in range(1, len(pos)):
        pos[k] = max(pos[k], pos[k - 1] + gap)
    shift = (sum(want) - sum(pos)) / len(pos)            # keep the group centred on the curves
    pos = [p + shift for p in pos]
    for k in range(len(pos) - 2, -1, -1):
        pos[k] = min(pos[k], pos[k + 1] - gap)
    for (x, y, text, color), w, p in zip(items, want, pos):
        end_label(ax, x, y, text, color, dy=p - w)


def hgrid(ax):
    ax.grid(True, axis="y")
    ax.set_axisbelow(True)


# --------------------------------------------------------- balanced fields
R_DISP = np.linspace(0.0, 1000.0e3, 1001)          # regular display grid (1 km)


def v_subcell(R, r_col, r_out):
    """Tangential wind at radii r_out from one level of the balanced model.

    Inside each potential-radius cell zeta is constant (that is the model's own
    representation), so  M = f R_i^2/2 + (zeta/2)(r^2 - r_i^2)  and  v = M/r - f r/2.
    This avoids the kinks that linear interpolation produces in cells that are
    hundreds of km wide where zeta -> 0 (upper-level outflow).
    """
    s = r_col ** 2
    i = np.clip(np.searchsorted(r_col, r_out) - 1, 0, len(r_col) - 2)
    zeta = F0 * (R[i + 1] ** 2 - R[i] ** 2) / (s[i + 1] - s[i])
    M = 0.5 * F0 * R[i] ** 2 + 0.5 * zeta * (r_out ** 2 - s[i])
    v = np.where(r_out > 0, M / np.maximum(r_out, 1.0) - 0.5 * F0 * r_out, 0.0)
    return np.where(r_out <= r_col[-1], v, np.nan)


def bal_v(d, hour):
    """v on a regular (r, z) grid, extended to z = 0 and z = 15 km for display."""
    n = int(round(hour))
    r, zh = d["snap_r"][n].astype(float), d["zh"] / 1e3
    R = d["R"][:r.shape[0]]
    V = np.stack([v_subcell(R, r[:, jh], R_DISP) for jh in range(r.shape[1])], axis=1)
    V = np.concatenate([V[:, :1], V, V[:, -1:]], axis=1)
    Z = np.concatenate([[0.0], zh, [d["z"][-1] / 1e3]])
    X, Zg = np.meshgrid(R_DISP / 1e3, Z, indexing="ij")
    return X, Zg, V


def bal_eta(d, hour):
    """eta (%) interpolated along each level onto the regular display grid."""
    n = int(round(hour))
    rth, eta, z = d["snap_r_th"][n].astype(float), 100 * d["snap_eta"][n], d["z"] / 1e3
    E = np.stack([np.interp(R_DISP, np.concatenate([[0.0], rth[:, j]]), np.concatenate([eta[:1, j], eta[:, j]]),
                            right=np.nan) for j in range(rth.shape[1])], axis=1)
    X, Zg = np.meshgrid(R_DISP / 1e3, z, indexing="ij")
    return X, Zg, E


ETA_LEV = np.array([-2, -1, -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10])
ETA_CMAP = ListedColormap(CM_ETA_NEG + CM_ETA_POS)
ETA_CMAP.set_under("#241a5e")
ETA_CMAP.set_over("#3a1203")
ETA_NORM = BoundaryNorm(ETA_LEV, ETA_CMAP.N)


def panel_v(ax, d, hour, rmax, step, vmin, vmax, title):
    X, Z, V = bal_v(d, hour)
    lev = np.arange(np.floor(vmin / step) * step, vmax + step, step)
    cf = ax.contourf(X, Z, V, levels=lev, cmap=CM_DIV, norm=TwoSlopeNorm(0.0, vmin, vmax), extend="both")
    ln = lev[lev != 0]
    cs = ax.contour(X, Z, V, levels=ln, colors=INK, linewidths=0.5,
                    linestyles=["--" if l < 0 else "-" for l in ln])
    ax.contour(X, Z, V, levels=[0], colors=INK, linewidths=1.6)
    ax.clabel(cs, levels=[l for l in ln if abs(l) % (2 * step) == 0][:12], fmt="%g", fontsize=6.5, inline_spacing=1)
    ax.set_xlim(0, rmax); ax.set_ylim(0, 15)
    ax.set_title(title, loc="left")
    ax.text(0.98, 0.04, f"max {np.nanmax(V):.1f} m/s\nmin {np.nanmin(V):.1f} m/s", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=7.5, color=INK, bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
    return cf


def panel_eta(ax, d, hour, rmax, step, title):
    X, Z, E = bal_eta(d, hour)
    cf = ax.contourf(X, Z, E, levels=ETA_LEV, cmap=ETA_CMAP, norm=ETA_NORM, extend="both")
    lev = np.arange(-2.0, 20.0 + step / 2, step)
    lev = lev[np.abs(lev) > 1e-9]
    ax.contour(X, Z, E, levels=lev, colors=INK, linewidths=0.45,
               linestyles=["--" if l < 0 else "-" for l in lev])
    ax.contour(X, Z, E, levels=[0], colors=INK, linewidths=1.6)
    ax.set_xlim(0, rmax); ax.set_ylim(0, 15)
    ax.set_title(title, loc="left")
    ax.text(0.98, 0.04, f"max η {np.nanmax(E):.2f} %", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=7.5, bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
    return cf


def cross_section_figure(rows, rmax, vstep, estep, vmin, vmax, suptitle, name):
    fig, axs = plt.subplots(len(rows), 2, figsize=(10.5, 2.75 * len(rows) + 0.8), sharex=True,
                            constrained_layout=True)
    for k, (exp, hour, tag) in enumerate(rows):
        d = load(exp)
        cfv = panel_v(axs[k, 0], d, hour, rmax, vstep, vmin, vmax, f"v  ·  {tag}")
        cfe = panel_eta(axs[k, 1], d, hour, rmax, estep, f"η  ·  {tag}")
        for a in axs[k]:
            a.set_ylabel("z (km)")
            p_axis(a)
    for a in axs[-1]:
        a.set_xlabel("r (km)")
    fig.colorbar(cfv, ax=axs[:, 0], orientation="horizontal", shrink=0.8, pad=0.02,
                 label=f"tangential wind v (m/s); lines every {vstep:g} m/s, dashed < 0")
    fig.colorbar(cfe, ax=axs[:, 1], orientation="horizontal", shrink=0.8, pad=0.02,
                 label=f"dynamic efficiency η (%); lines every {estep:g} %")
    fig.suptitle(suptitle, x=0.01, ha="left", fontsize=11)
    save(fig, name)


# ===================================================================== figs
def fig01():
    lin, nl = load("PE_lin"), load("PE_nl")
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    for key, d in (("lin", lin), ("nl", nl)):
        t = d["t"] / 3600
        ax.plot(t, d["ps0"], color=COL[key], ls=LS[key])
        end_label(ax, t, d["ps0"], f"{NAME[key]}  {d['ps0'][-1]:.1f} hPa", COL[key])
    ax.set_xlim(0, 120); ax.set_xticks(range(0, 121, 24)); ax.set_ylim(980, 1011)
    ax.set_xlabel("time (h)"); ax.set_ylabel("central surface pressure (hPa)")
    hgrid(ax)
    rate = (lin["ps0"][0] - lin["ps0"][-1]) / 5
    ax.set_title(f"Fig. 1  central surface pressure (PE model, 500 hPa heating)\nlinear tendency {rate:.2f} hPa/day (paper 0.75)", loc="left")
    save(fig, "fig01.png")


def fig02():
    lin, nl = load("PE_lin"), load("PE_nl")
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.6), constrained_layout=True)
    for key, d in (("lin", lin), ("nl", nl)):
        t = d["t"] / 3600
        axs[0].plot(t[1:], d["rmw"][1:] / 1e3, color=COL[key], ls=LS[key])
        end_label(axs[0], t, d["rmw"] / 1e3, f"{NAME[key]} {d['rmw'][-1]/1e3:.0f} km", COL[key])
        axs[1].plot(t, d["vmax"], color=COL[key], ls=LS[key])
        end_label(axs[1], t, d["vmax"], f"{NAME[key]} {d['vmax'][-1]:.1f} m/s", COL[key])
    axs[0].set_ylim(0, 180); axs[0].set_ylabel("radius of max wind (km)")
    axs[1].set_ylim(0, 35); axs[1].set_ylabel("max low-level tangential wind (m/s)")
    for a, tt in zip(axs, ("(a) radius of maximum wind", "(b) maximum low-level wind")):
        a.set_xlim(0, 120); a.set_xticks(range(0, 121, 24)); a.set_xlabel("time (h)"); a.set_title(tt, loc="left"); hgrid(a)
    fig.suptitle("Fig. 2  linear vs nonlinear primitive-equation model (lowest level z = 0.25 km)", x=0.01, ha="left", fontsize=11)
    save(fig, "fig02.png")


def fig03():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.6), constrained_layout=True)
    for key in ("B400", "B500", "B600"):
        d = load(key); t = d["t"] / 3600
        axs[0].plot(t[1:], d["rmw"][1:] / 1e3, color=COL[key], ls=LS[key])
        end_label(axs[0], t, d["rmw"] / 1e3, f"{NAME[key]} {d['rmw'][-1]/1e3:.0f} km", COL[key],
                  dy={"B500": 6, "B600": -7}.get(key, 0))
        m = d["vmax"] <= 52
        axs[1].plot(t[m], d["vmax"][m], color=COL[key], ls=LS[key])
        end_label(axs[1], t[m], d["vmax"][m], f"{NAME[key]} {d['vmax'][m][-1]:.1f} m/s", COL[key])
    axs[0].set_ylim(0, 200); axs[0].set_ylabel("radius of max wind (km)")
    axs[1].set_ylim(0, 50); axs[1].set_ylabel("max low-level tangential wind (m/s)")
    axs[1].axhline(15, color=INK2, lw=0.8, ls=(0, (2, 2)))
    axs[1].text(2, 15.6, "15 m/s (Fig. 8)", color=INK2, fontsize=7.5)
    for a, tt in zip(axs, ("(a) radius of maximum wind", "(b) maximum low-level wind (z = 0.5 km)")):
        a.set_xlim(0, 120); a.set_xticks(range(0, 121, 24)); a.set_xlabel("time (h)"); a.set_title(tt, loc="left"); hgrid(a)
    fig.suptitle("Fig. 3  balanced model, three vertical heating profiles", x=0.01, ha="left", fontsize=11)
    save(fig, "fig03.png")


def fig04():
    cross_section_figure([("B500", h, f"{h} h") for h in (24, 48, 72)], 1000, 1, 0.1, -8, 16,
                         "Fig. 4  balanced model, 500 hPa heating: v (left) and η (right), r = 0-1000 km", "fig04.png")


def fig05():
    cross_section_figure([("B500", h, f"{h} h") for h in (72, 96, 120)], 250, 2, 0.5, -8, 34,
                         "Fig. 5  as Fig. 4 but r = 0-250 km at 72, 96, 120 h", "fig05.png")


def t15(d):
    i = int(np.argmax(d["vmax"] >= 15.0))
    return int(round(d["t"][i] / 3600))


def fig08():
    paper = {"B400": 120, "B500": 84, "B600": 60}
    rows = []
    for key in ("B400", "B500", "B600"):
        h = t15(load(key))
        rows.append((key, h, f"{NAME[key]} · {h} h (paper {paper[key]} h)"))
    cross_section_figure(rows, 250, 2, 0.5, -8, 16,
                         "Fig. 8  each vortex when its low-level v_max first reaches 15 m/s", "fig08.png")




def fig06_10(keys, name, title):
    fig, axs = plt.subplots(2, 1, figsize=(5.6, 6.6), sharex=True, constrained_layout=True)
    lab0, lab1 = [], []
    for key in keys:
        d = load(key); t = d["t"] / 3600
        axs[0].plot(t[1:], 100 * d["eta_bar"][1:], color=COL[key], ls=LS[key])
        lab0.append((t, 100 * d["eta_bar"], f"{NAME[key]} {100*d['eta_bar'][-1]:.2f}%", COL[key]))
        axs[1].plot(t, d["K"] / 1e14, color=COL[key], ls=LS[key])
        lab1.append((t, d["K"] / 1e14, f"{NAME[key]} {d['K'][-1]/1e14:.0f}", COL[key]))
    axs[0].set_ylabel("system efficiency  η̄ = C/H  (%)"); axs[0].set_ylim(0, 1.5)
    axs[1].set_ylabel("total kinetic energy (10¹⁴ J)"); axs[1].set_ylim(0, 420)
    axs[1].set_xlabel("time (h)"); axs[1].set_xlim(0, 120); axs[1].set_xticks(range(0, 121, 24))
    end_labels(axs[0], lab0); end_labels(axs[1], lab1)
    for a in axs:
        hgrid(a)
    axs[0].set_title(title, loc="left")
    save(fig, name)


def fig07():
    hours = (24, 48, 72, 96, 120)
    fig, axs = plt.subplots(3, 3, figsize=(10, 11), sharey=True, constrained_layout=True,
                            gridspec_kw=dict(width_ratios=[0.8, 1, 1]))
    zf = np.linspace(0, 15, 301)
    for row, key in enumerate(("B400", "B500", "B600")):
        d = load(key)
        h = Heating(int(key[1:]))
        z = d["z"] / 1e3
        q0 = h.qcp(0.0, zf * 1e3) * DAY
        ax = axs[row, 0]
        ax.fill_betweenx(zf, 0, q0, color=COL[key], alpha=0.25, lw=0)
        ax.plot(q0, zf, color=COL[key], lw=2.4)
        ax.set_xlim(0, 21); ax.set_xlabel("Q(0, z)/cp  (K/day)")
        ax.set_ylabel("z (km)"); ax.set_ylim(0, 15)
        ax.set_title(f"{NAME[key]}: heating at r = 0", loc="left")
        for k, hr in enumerate(hours):
            eta0 = 100 * d["snap_eta"][hr][0]
            q_at = CP * h.qcp(0.0, d["z"]) * rho_of_z(d["z"]) * 1e5        # Q rho at r = 0
            for col, prof, xl in ((1, eta0, "η(0, z)  (%)"), (2, eta0 / 100 * q_at, "η Q ρ  (10⁻⁵ W m⁻³)")):
                a = axs[row, col]
                f = PchipInterpolator(z, prof)
                a.plot(f(zf), zf, color=TIME_COL[k], lw=1.4 + 0.3 * k, label=f"{hr} h")
                a.plot(prof, z, "o", ms=2.5, color=TIME_COL[k])
                a.set_xlabel(xl)
        axs[row, 1].set_xlim(-0.5, 10); axs[row, 2].set_xlim(-20, 1000)
        for a in axs[row, 1:]:
            a.axvline(0, color=INK2, lw=0.6)
            hgrid(a)
        axs[row, 1].set_title("dynamic efficiency at the centre", loc="left")
        axs[row, 2].set_title("η Q ρ: where the conversion happens", loc="left")
        p_axis(axs[row, 2])
    axs[0, 1].legend(title="time", loc="upper right", fontsize=8)
    fig.suptitle("Fig. 7  vertical profiles at r = 0 (balanced model); curves leaving the panel are clipped as in the paper",
                 x=0.01, ha="left", fontsize=11)
    save(fig, "fig07.png")


def fig09():
    r = np.linspace(0, 750e3, 751)
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    specs = [("B500", "gauss", 150e3), ("R100", "ring", 100e3), ("R150", "ring", 150e3), ("R200", "ring", 200e3)]
    for key, kind, r0 in specs:
        hval = horizontal(r, kind, r0)
        F = np.trapz(hval * r, r)
        ax.plot(r / 1e3, hval, color=COL[key], ls=LS[key])
        i = int(np.argmax(hval))
        lab = "centre (Gaussian, r0 = 150 km)" if kind == "gauss" else NAME[key]
        ax.annotate(f"{lab}\npeak {hval[i]:.2f}, total ∝ {F/1e10:.2f}", (r[i] / 1e3, hval[i]),
                    xytext=(12, 6), textcoords="offset points", fontsize=7.5,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=COL[key], lw=1))
    ax.set_xlim(0, 750); ax.set_ylim(0, 3.3)
    ax.set_xlabel("r (km)"); ax.set_ylabel("Q(r) / Q1(z)   (horizontal factor)")
    ax.axvline(250, color=INK2, lw=0.6, ls=(0, (2, 2)))
    ax.text(254, 3.1, "r1 = 250 km", color=INK2, fontsize=7.5)
    hgrid(ax)
    ax.set_title("Fig. 9  radial distribution of the heat source", loc="left")
    save(fig, "fig09.png")


def fig11():
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    cols = {"psi": "#0b0b0b", "theta": "#eb6834", "r": "#2a78d6", "zeta": "#1baf7a"}
    for i in range(3):
        for j in range(3):
            ax.plot(i, j, "s", color=cols["psi"], ms=7)
            ax.text(i + 0.04, j + 0.05, "ψ*", fontsize=9)
            if i < 2:
                ax.plot(i + 0.5, j, "o", color=cols["theta"], ms=8)
                ax.text(i + 0.54, j + 0.05, "θ, w*, η", fontsize=8.5, color=INK)
            if j < 2:
                ax.plot(i, j + 0.5, "D", color=cols["r"], ms=7)
                ax.text(i + 0.04, j + 0.55, "r, u*, s", fontsize=8.5)
            if i < 2 and j < 2:
                ax.plot(i + 0.5, j + 0.5, "^", color=cols["zeta"], ms=8)
                ax.text(i + 0.54, j + 0.55, "ζ, q", fontsize=8.5)
    for v in range(3):
        ax.axvline(v, color=GRID, lw=1.2, zorder=0); ax.axhline(v, color=GRID, lw=1.2, zorder=0)
    for v in (0.5, 1.5):
        ax.axvline(v, color=GRID, lw=0.8, ls="--", zorder=0); ax.axhline(v, color=GRID, lw=0.8, ls="--", zorder=0)
    ax.set_xticks([0, 0.5, 1, 1.5, 2]); ax.set_xticklabels(["i−1", "i−½", "i", "i+½", "i+1"])
    ax.set_yticks([0, 0.5, 1, 1.5, 2]); ax.set_yticklabels(["j−1", "j−½", "j", "j+½", "j+1"])
    ax.set_xlim(-0.3, 2.6); ax.set_ylim(-0.3, 2.4)
    ax.set_xlabel("potential radius R  (ΔR = 20 km, I = 50 → R = 0-1000 km)")
    ax.set_ylabel("pseudo-height Z  (ΔZ = 1 km, J = 15)")
    ax.set_title("Fig. 11  staggered grid of the transformed balanced model", loc="left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    save(fig, "fig11.png")


def fig12():
    m = vertical_modes()
    paper = dict(c=[52.7, 31.1, 21.8, 16.3, 13.4], mu=[1054, 622, 436, 326, 268], lam=[1530, 795, 524, 377, 303])
    zz = np.concatenate([[0], m["z"], [15e3]]) / 1e3
    fig, ax = plt.subplots(figsize=(7.4, 5.6))
    zfine = np.linspace(0, 15, 301)
    for k in range(5):
        Z = np.concatenate([[0], m["Z"][:, k], [0]])
        ax.plot(PchipInterpolator(zz, Z)(zfine), zfine, color=MODE_COL[k], lw=1.8)
        ax.plot(Z, zz, "o", color=MODE_COL[k], ms=3.5)
        upper = zz >= (0 if k == 0 else 8.0)
        j = int(np.flatnonzero(upper)[np.argmax(np.abs(Z[upper]))])
        ax.annotate(f"m={k+1}", (Z[j], zz[j]), xytext=(4 if Z[j] > 0 else -30, 0), textcoords="offset points",
                    fontsize=8, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=MODE_COL[k], lw=1))
    ax.axvline(0, color=INK2, lw=0.6)
    ax.set_ylim(0, 15); ax.set_xlabel("Z_m   (normalised Zᵀ D Z = 1)"); ax.set_ylabel("z (km)")
    rows = ["m   c_m (m/s)      μ⁻¹ (km)       λ⁻¹ (km)", "     ours paper   ours paper   ours paper"]
    for k in range(5):
        rows.append(f"{k+1}  {m['c'][k]:5.1f} {paper['c'][k]:5.1f}  {1/m['mu'][k]/1e3:5.0f} {paper['mu'][k]:5d}"
                    f"  {1/m['lam'][k]/1e3:5.0f} {paper['lam'][k]:5d}")
    ax.text(1.02, 0.98, "\n".join(rows), transform=ax.transAxes, va="top", family="monospace", fontsize=7.5)
    ax.set_title("Fig. 12  vertical structure functions of the reference sounding\n(f = 5×10⁻⁵ s⁻¹, R̂ = 1000 km)", loc="left")
    save(fig, "fig12.png")


# ================================================================ auxiliary
def aux01_initial_state():
    zs = np.arange(0.0, 15.01e3, 1000.0)                         # the model's theta levels
    th = theta_bar(zs)
    p, T = p_of_z(zs), theta_bar(zs) * (1.0 - zs / C.HS)          # T = theta * (p/p0)^kappa
    z = np.linspace(0, 15e3, 301)
    fig, axs = plt.subplots(1, 4, figsize=(13, 4.0), constrained_layout=True,
                            gridspec_kw=dict(width_ratios=[1, 1, 1, 2.2]))
    ax = axs[0]
    ax.plot(T - 273.15, p / 100, "o-", color=COL["B400"], ms=3, lw=1.6)
    ax.set_yscale("log"); ax.set_ylim(1000, 90); ax.set_yticks(P_TICKS); ax.set_yticklabels(P_TICKS)
    ax.set_xlabel("T (°C)"); ax.set_ylabel("p (hPa)"); ax.set_title(f"(a) {SND_LABEL[SOUNDING]}", loc="left"); hgrid(ax)
    ax = axs[1]
    ax.plot(theta_bar(z), z / 1e3, color=COL["B500"]); ax.plot(th, zs / 1e3, "o", color=COL["B500"], ms=3)
    ax.set_ylim(0, 15); ax.set_xlim(295, 400); ax.set_xlabel("θ̄ (K)"); ax.set_ylabel("pseudo-height z (km)")
    ax.set_title("(b) potential temperature", loc="left"); hgrid(ax)
    ax = axs[2]
    ax.plot(n2_bar(z) * 1e4, z / 1e3, color=COL["B600"])
    ax.set_ylim(0, 15); ax.set_xlim(0, 6); ax.set_xlabel("N² (10⁻⁴ s⁻²)")
    ax.set_title("(c) static stability", loc="left"); hgrid(ax); p_axis(ax)
    ax = axs[3]
    r = np.linspace(0, 600e3, 241)
    R, Z = np.meshgrid(r, z)
    q = Heating(500).qcp(R, Z) * DAY
    cf = ax.contourf(R / 1e3, Z / 1e3, q, levels=np.arange(0, 19, 1.5), cmap=CM_HEAT)
    cs = ax.contour(R / 1e3, Z / 1e3, theta_bar(Z), levels=np.arange(300, 400, 5), colors=INK2, linewidths=0.7)
    ax.clabel(cs, levels=np.arange(300, 400, 10), fmt="%d K", fontsize=6.5)
    ax.set_xlabel("r (km)"); ax.set_ylabel("z (km)"); ax.set_ylim(0, 15)
    ax.set_title("(d) t = 0: resting atmosphere (u = v = w = 0), flat isentropes;\n     shading = heating switched on at t = 0 (500 hPa case)", loc="left")
    fig.colorbar(cf, ax=ax, label="Q/cp (K/day)")
    p_axis(ax)
    fig.suptitle("Initial state: a horizontally uniform, resting tropical atmosphere on an f-plane (f = 5×10⁻⁵ s⁻¹, ~20°N)",
                 x=0.01, ha="left", fontsize=11)
    save(fig, "aux01_initial_state.png")


def aux02_heating():
    fig = plt.figure(figsize=(14, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 4)
    z = np.linspace(0, 15e3, 301)
    ax = fig.add_subplot(gs[0, 0])
    for key in ("B400", "B500", "B600"):
        q = Heating(int(key[1:])).qcp(0.0, z) * DAY
        ax.plot(q, z / 1e3, color=COL[key], ls=LS[key])
        i = int(np.argmax(q))
        ax.annotate(f"{NAME[key]}\n{q[i]:.1f} K/day", (q[i], z[i] / 1e3), xytext=(-20, 14 if key == "B400" else (-2 if key == "B500" else -22)),
                    textcoords="offset points", fontsize=7.5, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=COL[key]))
    ax.set_ylim(0, 15); ax.set_xlim(0, 24); ax.set_xlabel("Q(0, z)/cp (K/day)"); ax.set_ylabel("z (km)")
    ax.set_title("(a) vertical profiles at r = 0\n     (same column-integrated heating)", loc="left"); hgrid(ax); p_axis(ax)
    r = np.linspace(0, 500e3, 201)
    Rg, Zg = np.meshgrid(r, z)
    for k, key in enumerate(("B400", "B500", "B600")):
        ax = fig.add_subplot(gs[0, k + 1])
        q = Heating(int(key[1:])).qcp(Rg, Zg) * DAY
        cf = ax.contourf(Rg / 1e3, Zg / 1e3, q, levels=np.arange(0, 21, 1.5), cmap=CM_HEAT, extend="max")
        ax.contour(Rg / 1e3, Zg / 1e3, q, levels=[2, 6, 10, 14, 18], colors=INK2, linewidths=0.5)
        ax.set_title(f"({'bcd'[k]}) r–z section, {NAME[key]}", loc="left"); ax.set_xlabel("r (km)"); ax.set_ylim(0, 15)
    fig.colorbar(cf, ax=ax, label="Q/cp (K/day)")
    # plan views at 500 hPa
    L = 500e3
    x = np.linspace(-L, L, 301)
    X, Y = np.meshgrid(x, x)
    rr = np.hypot(X, Y)
    zmid = z_of_p(5.0e4)
    specs = [("B500", "gauss", 150e3, "centre (Gaussian r0 = 150 km)"), ("R100", "ring", 100e3, NAME["R100"]),
             ("R150", "ring", 150e3, NAME["R150"]), ("R200", "ring", 200e3, NAME["R200"])]
    for k, (key, kind, r0, lab) in enumerate(specs):
        ax = fig.add_subplot(gs[1, k])
        q = Heating(500, kind, r0).qcp(rr, zmid) * DAY
        cf2 = ax.pcolormesh(X / 1e3, Y / 1e3, q, cmap=CM_HEAT, vmin=0, vmax=18, shading="auto")
        ax.contour(X / 1e3, Y / 1e3, q, levels=[2, 5, 10, 15], colors=INK2, linewidths=0.5)
        for rc in (100, 250):
            ax.add_patch(plt.Circle((0, 0), rc, fill=False, color=INK2, lw=0.6, ls=(0, (2, 2))))
        ax.set_aspect("equal"); ax.set_xlabel("x (km)")
        if k == 0:
            ax.set_ylabel("y (km)")
        ax.set_title(f"({'efgh'[k]}) plan view at 500 hPa\n     {lab}, max {q.max():.1f} K/day", loc="left")
    fig.colorbar(cf2, ax=ax, label="Q/cp at 500 hPa (K/day)")
    fig.suptitle("Heating used in the experiments: fixed in space and time, switched on at t = 0  (dashed circles: r = 100, 250 km)",
                 x=0.01, ha="left", fontsize=11)
    save(fig, "aux02_heating.png")


def _plan(ax, rf, uf, rc, vc, L, vmax, title, step=45e3):
    x = np.linspace(-L, L, 241)
    X, Y = np.meshgrid(x, x)
    rr = np.hypot(X, Y)
    v = np.interp(rr, rc, vc)
    u = np.interp(rr, rf, uf)
    ph = np.arctan2(Y, X)
    U, V = u * np.cos(ph) - v * np.sin(ph), u * np.sin(ph) + v * np.cos(ph)
    spd = np.hypot(U, V)
    pm = ax.pcolormesh(X / 1e3, Y / 1e3, spd, cmap=CM_SPD, vmin=0, vmax=vmax, shading="auto")
    xs = np.arange(-L + step / 2, L, step)
    XS, YS = np.meshgrid(xs, xs)
    rs = np.hypot(XS, YS)
    vs, us, ps = np.interp(rs, rc, vc), np.interp(rs, rf, uf), np.arctan2(YS, XS)
    US, VS = us * np.cos(ps) - vs * np.sin(ps), us * np.sin(ps) + vs * np.cos(ps)
    ax.quiver(XS / 1e3, YS / 1e3, US, VS, color=INK, scale=vmax * 14, width=0.0045)
    ax.set_aspect("equal"); ax.set_xlim(-L / 1e3, L / 1e3); ax.set_ylim(-L / 1e3, L / 1e3)
    ax.set_title(title, loc="left", fontsize=9)
    return pm


def _plan_u(ax, rf, uf, L, ulim, title):
    x = np.linspace(-L, L, 241)
    X, Y = np.meshgrid(x, x)
    u = np.interp(np.hypot(X, Y), rf, uf)
    pm = ax.pcolormesh(X / 1e3, Y / 1e3, u, cmap=CM_DIV, norm=TwoSlopeNorm(0, -ulim, ulim), shading="auto")
    ax.contour(X / 1e3, Y / 1e3, u, levels=[0], colors=INK, linewidths=0.8)
    ax.set_aspect("equal"); ax.set_title(title, loc="left", fontsize=9)
    return pm


def aux03_plan_view_PE():
    lin, nl = load("PE_lin"), load("PE_nl")
    hours = (48, 96, 120)
    fig, axs = plt.subplots(4, 3, figsize=(11.5, 15.2), constrained_layout=True)
    k_up = int(np.argmin(np.abs(nl["zc"] - 12.25e3)))
    up_tag = f"z = {nl['zc'][k_up]/1e3:.2f} km (~{p_of_z(nl['zc'][k_up])/100:.0f} hPa)"
    for c, h in enumerate(hours):
        n = int(np.argmin(np.abs(nl["snap_t"] / 3600 - h)))
        for row, (d, k, L, vmax, tag) in enumerate(((nl, 0, 400e3, 32, "nonlinear, z = 0.25 km"),
                                                    (lin, 0, 400e3, 32, "linear, z = 0.25 km"),
                                                    (nl, k_up, 800e3, 12, f"nonlinear, {up_tag}"))):
            uf, vc = d["snap_u"][n][:, k], d["snap_v"][n][:, k]
            pm = _plan(axs[row, c], d["rf"], uf, d["rc"], vc, L, vmax,
                       f"{tag}, {h} h\nmax |V| {np.hypot(np.interp(d['rc'], d['rf'], uf), vc).max():.1f} m/s",
                       step=L / 9)
            if c == 2:
                fig.colorbar(pm, ax=axs[row, :], label="wind speed (m/s)", shrink=0.9)
    n = int(np.argmin(np.abs(nl["snap_t"] / 3600 - 120)))
    for c, (d, k, L, tag) in enumerate(((nl, 0, 400e3, "nonlinear, z = 0.25 km"), (lin, 0, 400e3, "linear, z = 0.25 km"),
                                        (nl, k_up, 800e3, f"nonlinear, {up_tag}"))):
        uf = d["snap_u"][n][:, k]
        ulim = 0.8 if k == 0 else 2.5
        pm = _plan_u(axs[3, c], d["rf"], uf, L, ulim,
                     f"radial wind u, {tag}, 120 h\nstrongest {'inflow' if k == 0 else 'outflow'} "
                     f"{(uf.min() if k == 0 else uf.max()):.2f} m/s")
        fig.colorbar(pm, ax=axs[3, c], orientation="horizontal", shrink=0.85, pad=0.02,
                     label="u (m/s): blue inflow, red outflow")
    for a in axs[-1]:
        a.set_xlabel("x (km)")
    for a in axs[:, 0]:
        a.set_ylabel("y (km)")
    fig.suptitle("Plan views of the PE vortex (axisymmetric fields drawn in x–y). Arrows = total horizontal wind.\n"
                 "Row 1: low level, nonlinear. Row 2: same height, linear. Row 3: upper-level anticyclonic outflow (note ±800 km).\n"
                 "Row 4: the weak secondary circulation that drives everything: low-level inflow, upper-level outflow.",
                 x=0.01, ha="left", fontsize=11)
    save(fig, "aux03_plan_view_PE.png")


def aux04_PE_sections():
    lin, nl = load("PE_lin"), load("PE_nl")
    n = int(np.argmin(np.abs(nl["snap_t"] / 3600 - 120)))
    fig, axs = plt.subplots(2, 4, figsize=(15, 6.6), sharex=True, sharey=True, constrained_layout=True)
    specs = [("v", "v (m/s)", 4, -16, 32), ("th", "θ′ (K)", 1, -4, 8), ("u", "u (m/s)", 1, -6, 6), ("w", "w (cm/s)", 2, -4, 12)]
    for row, (d, tag) in enumerate(((lin, "linear"), (nl, "nonlinear"))):
        for c, (var, lab, step, vmin, vmax) in enumerate(specs):
            ax = axs[row, c]
            if var == "v":
                X, Z, F = d["rc"], d["zc"], d["snap_v"][n]
            elif var == "u":
                X, Z, F = d["rf"], d["zc"], d["snap_u"][n]
            elif var == "th":
                X, Z, F = d["rc"], d["zf"], d["snap_th"][n]
            else:
                X, Z, F = d["rc"], d["zf"], 100 * d["snap_w"][n]
            lev = np.arange(vmin, vmax + step, step)
            cf = ax.contourf(X / 1e3, Z / 1e3, F.T, levels=lev, cmap=CM_DIV, norm=TwoSlopeNorm(0, vmin, vmax), extend="both")
            ln = lev[lev != 0]
            ax.contour(X / 1e3, Z / 1e3, F.T, levels=ln, colors=INK, linewidths=0.4, linestyles=["--" if l < 0 else "-" for l in ln])
            ax.set_xlim(0, 500); ax.set_ylim(0, 15)
            ax.set_title(f"{tag}: {lab}, 120 h   [{F.min():.1f}, {F.max():.1f}]", loc="left", fontsize=9)
            if row == 1:
                ax.set_xlabel("r (km)"); fig.colorbar(cf, ax=axs[:, c], orientation="horizontal", shrink=0.85, label=lab)
        axs[row, 0].set_ylabel("z (km)")
    fig.suptitle("PE model at 120 h, 500 hPa heating: linear (top) vs nonlinear (bottom)", x=0.01, ha="left", fontsize=11)
    save(fig, "aux04_PE_sections.png")


def aux05_transformed_grid():
    d = load("B500")
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.4), sharey=True, constrained_layout=True)
    zh = d["zh"] / 1e3
    for ax, h in zip(axs, (0, 72, 120)):
        r = d["snap_r"][h] / 1e3
        for i in range(2, 41, 2):
            ax.plot(r[i], zh, color=CM_R(i / 40), lw=1.1)
        ax.set_xlim(0, 650); ax.set_ylim(0, 15); ax.set_xlabel("physical radius r (km)")
        ax.set_title(f"{h} h", loc="left")
        hgrid(ax)
    axs[0].set_ylabel("z (km)")
    sm = plt.cm.ScalarMappable(cmap=CM_R, norm=plt.Normalize(0, 800))
    fig.colorbar(sm, ax=axs, label="potential radius R (km) of each line")
    fig.suptitle("Where each potential-radius column R = const sits in physical space (absolute angular momentum surfaces), "
                 "500 hPa case.\nLines bunch toward the centre at low levels (spin-up) and splay outward aloft (outflow, ζ → 0): "
                 "the R-grid automatically zooms into the core.", x=0.01, ha="left", fontsize=10.5)
    save(fig, "aux05_transformed_grid.png")


def aux06_pv():
    d = load("B500")
    from hs86.common import base_rhoq
    qb = base_rhoq(int(d["J"]), float(d["dZ"])) / d["rho_h"]
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.6), sharey=True, constrained_layout=True)
    for ax, h in zip(axs, (24, 72, 120)):
        q = d["snap_q"][h] / qb[None, :]
        r = d["snap_r"][h].astype(float)
        rc = 0.5 * (r[:-1] + r[1:])                     # q sits at cell centres (i+1/2, j+1/2)
        Q = np.stack([np.interp(R_DISP, rc[:, jh], q[:, jh], right=np.nan) for jh in range(q.shape[1])], axis=1)
        Xg, Zg = np.meshgrid(R_DISP / 1e3, d["zh"] / 1e3, indexing="ij")
        lev = [0.02, 0.05, 0.1, 0.2, 0.5, 0.8, 1.25, 2, 5, 10, 20, 50]
        cf = ax.contourf(Xg, Zg, np.clip(Q, 0.02, 60), levels=lev, cmap=CM_DIV, norm=LogNorm(0.02, 50), extend="both")
        ax.contour(Xg, Zg, Q, levels=[1], colors=INK2, linewidths=0.6)
        X, Zv, V = bal_v(d, h)
        cs = ax.contour(X, Zv, V, levels=[-4, 4, 12, 20, 28], colors=INK, linewidths=0.9)
        ax.clabel(cs, fmt="%g", fontsize=6.5)
        ax.set_xlim(0, 400); ax.set_ylim(0.5, 14.5); ax.set_xlabel("r (km)")
        ax.set_title(f"{h} h", loc="left")
    axs[0].set_ylabel("z (km)")
    cb = fig.colorbar(cf, ax=axs, label="potential vorticity q / q(rest)   (log scale)")
    cb.set_ticks([0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50])
    cb.set_ticklabels(["0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5", "10", "20", "50"])
    cb.minorticks_off()
    fig.suptitle("Potential vorticity of the balanced vortex (shading) and v (black lines, m/s), 500 hPa case.\n"
                 "Heating builds a PV tower below its peak and destroys PV above it: a near-zero-PV outflow layer forms at 11–13 km.",
                 x=0.01, ha="left", fontsize=10.5)
    save(fig, "aux06_pv.png")


def aux07_eta_heating_overlap(hour=120):
    keys = ("B500", "R100", "R150", "R200")
    L = 400e3
    x = np.linspace(-L, L, 241)
    X, Y = np.meshgrid(x, x)
    rr = np.hypot(X, Y) / 1e3
    j = 5                                       # z = 5 km, near the 500 hPa heating peak
    fig, axs = plt.subplots(2, 4, figsize=(15, 7.8), constrained_layout=True)
    for c, key in enumerate(keys):
        d = load(key)
        rth = d["snap_r_th"][hour][:, j] / 1e3
        eta = 100 * d["snap_eta"][hour][:, j]
        qcp = d["snap_Qcp"][hour][:, j] * DAY
        Eta = np.interp(rr, np.concatenate([[0], rth]), np.concatenate([eta[:1], eta]))
        Q = np.interp(rr, np.concatenate([[0], rth]), np.concatenate([qcp[:1], qcp]))
        ax = axs[0, c]
        pm = ax.pcolormesh(X / 1e3, Y / 1e3, Q, cmap=CM_HEAT, vmin=0, vmax=18, shading="auto")
        cs = ax.contour(X / 1e3, Y / 1e3, Eta, levels=[0.5, 1, 2, 3, 5, 8], colors=COL["R100"], linewidths=1.2)
        ax.clabel(cs, fmt="%g%%", fontsize=7)
        ax.set_title(f"{NAME[key] if key != 'B500' else 'centre heating (500 hPa)'}\nshading Q/cp, lines η, z = {d['z'][j]/1e3:.0f} km, {hour} h",
                     loc="left", fontsize=9)
        ax2 = axs[1, c]
        prod = Eta / 100 * Q
        pm2 = ax2.pcolormesh(X / 1e3, Y / 1e3, prod, cmap=CM_HEAT, vmin=0, vmax=0.4, shading="auto")
        ax2.set_title(f"η × Q/cp  (K/day of 'useful' heating)\nη̄ (whole vortex) = {100*d['eta_bar'][hour]:.2f} %", loc="left", fontsize=9)
        for a in (ax, ax2):
            a.set_aspect("equal"); a.set_xlim(-L / 1e3, L / 1e3); a.set_ylim(-L / 1e3, L / 1e3)
    fig.colorbar(pm, ax=axs[0, :], label="Q/cp (K/day)", shrink=0.9)
    fig.colorbar(pm2, ax=axs[1, :], label="η Q/cp (K/day)", shrink=0.9)
    fig.suptitle("Why ring heating is less efficient: heating (shading) vs the efficiency field η (purple lines) in plan view.\n"
                 "η is largest in the vortex core; heat released in the core is converted to kinetic energy, heat in a distant ring mostly is not.",
                 x=0.01, ha="left", fontsize=10.5)
    save(fig, "aux07_eta_heating_overlap.png")


PAPER_EYE = {  # read by eye from the paper's figures (approximate)
    "eta_bar_B500": ([12, 24, 48, 72, 96, 120], [0.12, 0.25, 0.48, 0.73, 0.98, 1.22]),
    "vmax_B500": ([24, 48, 72, 96, 120], [4, 8.5, 14, 21, 30]),
    "rmw_B500": ([24, 48, 72, 96, 120], [118, 85, 60, 42, 27]),
    "K_B500": ([48, 72, 96, 120], [52, 120, 215, 325]),
}


def aux08_checks():
    b, hi = load("B500"), load("B500_hires")
    fig, axs = plt.subplots(2, 3, figsize=(15, 8.2), constrained_layout=True)
    t = b["t"] / 3600
    ax = axs[0, 0]
    dkdt = np.gradient(b["K"], b["t"])
    ax.plot(t, b["C"] / 1e11, color=COL["B500"], label="C = ∫∫ηQρ (diagnosed from η)")
    ax.plot(t, dkdt / 1e11, color=INK2, ls="--", label="dK/dt (from the model run)")
    ax.set_ylabel("10¹¹ W"); ax.set_title("(a) energy budget closes: dK/dt = C", loc="left"); ax.legend(fontsize=8)
    ax = axs[0, 1]
    for d, lab, ls in ((b, "paper grid 50×15 (ΔR 20 km, ΔZ 1 km)", "-"), (hi, "double resolution 100×30", "--")):
        ax.plot(d["t"][1:] / 3600, 100 * d["eta_bar"][1:], color=COL["B500"], ls=ls, label=lab)
    tp, vp = PAPER_EYE["eta_bar_B500"]
    ax.plot(tp, vp, "o", color=INK, ms=5, label="paper Fig. 6 (read by eye)")
    ax.set_ylabel("η̄ (%)"); ax.set_ylim(0, 1.4); ax.set_title("(b) η̄, 500 hPa: resolution & paper", loc="left"); ax.legend(fontsize=8)
    ax = axs[0, 2]
    for d, lab, ls in ((b, "balanced, paper grid", "-"), (hi, "balanced, double res.", "--")):
        ax.plot(d["t"] / 3600, d["vmax"], color=COL["B500"], ls=ls, label=lab)
    for key, lab, ls in (("PE_nl", "PE nonlinear, K_h = 500 m²/s", "-"), ("PE_nl_kh100", "PE nonlinear, K_h = 100 m²/s", ":")):
        d = load(key)
        ax.plot(d["t"] / 3600, d["vmax"], color=INK2, ls=ls, label=lab)
    tp, vp = PAPER_EYE["vmax_B500"]
    ax.plot(tp, vp, "o", color=INK, ms=5, label="paper Fig. 3 (read by eye)")
    ax.set_ylabel("max low-level v (m/s)"); ax.set_title("(c) v_max: balanced vs PE vs paper", loc="left"); ax.legend(fontsize=8)
    ax = axs[1, 0]
    for key in ("B400", "B500", "B600"):
        for suf, ls, lab in (("", "-", SND_LABEL[SOUNDING]), ("_uniN2", ":", "uniform N²")):
            d = load(key + suf)
            ax.plot(d["t"][1:] / 3600, 100 * d["eta_bar"][1:], color=COL[key], ls=ls,
                    label=f"{NAME[key]}, {lab}")
    ax.set_ylabel("η̄ (%)"); ax.set_ylim(0, 1.4); ax.legend(fontsize=7, ncol=1)
    ax.set_title("(d) base-state sensitivity of η̄", loc="left")
    ax = axs[1, 1]
    for key in ("B400", "B500", "B600"):
        for suf, ls in (("", "-"), ("_uniN2", ":")):
            d = load(key + suf)
            ax.plot(d["t"] / 3600, d["K"] / 1e14, color=COL[key], ls=ls)
    tp, vp = PAPER_EYE["K_B500"]
    ax.plot(tp, vp, "o", color=INK, ms=5, label="paper Fig. 6, 500 hPa (read by eye)")
    ax.set_ylabel("K (10¹⁴ J)"); ax.legend(fontsize=8); ax.set_title("(e) kinetic energy (line styles as in d)", loc="left")
    ax = axs[1, 2]
    for key in ("B400", "B500", "B600"):
        d = load(key)
        ax.plot(d["t"] / 3600, d["q_clipped"], color=COL[key], ls=LS[key], label=NAME[key])
    ax.set_ylabel("grid cells with q < 0.02 q(rest)"); ax.legend(fontsize=8)
    ax.set_title("(f) near-zero / negative PV cells (floored)", loc="left")
    for a in axs.ravel():
        a.set_xlim(0, 120); a.set_xticks(range(0, 121, 24)); a.set_xlabel("time (h)"); hgrid(a)
    fig.suptitle("Checks: energy closure, resolution, PE vs balanced, base-state sensitivity, PV floor", x=0.01, ha="left", fontsize=11)
    save(fig, "aux08_checks.png")


def aux09_plan_view_balanced():
    keys = ("B400", "B500", "B600")
    L = 300e3
    x = np.linspace(-L, L, 241)
    X, Y = np.meshgrid(x, x)
    rr = np.hypot(X, Y)
    fig, axs = plt.subplots(2, 3, figsize=(13.5, 9.2), constrained_layout=True)
    for c, key in enumerate(keys):
        d = load(key)
        h = t15(d)
        R = d["R"][:d["snap_r"].shape[1]]
        for row, jh in enumerate((0, 8)):
            ax = axs[row, c]
            V = v_subcell(R, d["snap_r"][h][:, jh].astype(float), rr)
            pm = ax.pcolormesh(X / 1e3, Y / 1e3, V, cmap=CM_SPD, vmin=0, vmax=16, shading="auto")
            cs = ax.contour(X / 1e3, Y / 1e3, V, levels=[2, 5, 10, 15], colors=INK, linewidths=0.6)
            ax.clabel(cs, fmt="%g", fontsize=7)
            ax.add_patch(plt.Circle((0, 0), d["rmw"][h] / 1e3, fill=False, color=COL[key], lw=2))
            ax.set_aspect("equal")
            zt = d["zh"][jh] / 1e3
            ax.set_title(f"{NAME[key]} at {h} h, z = {zt:.1f} km (~{p_of_z(d['zh'][jh])/100:.0f} hPa)\n"
                         f"max v {np.nanmax(V):.1f} m/s", loc="left", fontsize=9)
            if row == 1:
                ax.set_xlabel("x (km)")
            if c == 0:
                ax.set_ylabel("y (km)")
    fig.colorbar(pm, ax=axs, label="tangential wind v (m/s)", shrink=0.8)
    fig.suptitle("Plan view of the three balanced vortices when each first reaches 15 m/s (same moment as Fig. 8). "
                 "Coloured circle = low-level RMW.\nNear the surface (top) they look alike (RMW 51-56 km); at 8.5 km (bottom) "
                 "the 400 hPa vortex is still strong while the 600 hPa vortex has vanished: the difference is depth.",
                 x=0.01, ha="left", fontsize=10.5)
    save(fig, "aux09_plan_view_balanced.png")


def summary():
    lines = ["| exp | t(15 m/s) h | v_max 24/48/72/96/120 h (m/s) | RMW 120 h (km) | η̄ 24/72/120 h (%) | K 120 h (10¹⁴ J) |",
             "|---|---|---|---|---|---|"]
    for key in ("B400", "B500", "B600", "R100", "R150", "R200", "B500_hires", "B400_uniN2", "B500_uniN2", "B600_uniN2"):
        d = load(key)
        vm = "/".join(f"{d['vmax'][h]:.1f}" for h in (24, 48, 72, 96, 120))
        eb = "/".join(f"{100*d['eta_bar'][h]:.2f}" for h in (24, 72, 120))
        tt = t15(d) if (d["vmax"] >= 15).any() else "–"
        lines.append(f"| {key} | {tt} | {vm} | {d['rmw'][-1]/1e3:.0f} | {eb} | {d['K'][-1]/1e14:.0f} |")
    for key in ("PE_lin", "PE_nl", "PE_nl_kh100"):
        d = load(key)
        lines.append(f"| {key} | – | " + "/".join(f"{d['vmax'][h]:.1f}" for h in (24, 48, 72, 96, 120))
                     + f" | {d['rmw'][-1]/1e3:.0f} | ps(120 h) = {d['ps0'][-1]:.1f} hPa | – |")
    txt = "\n".join(lines)
    open(os.path.join(DATA, "summary.md"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("jobs", nargs="*")
    ap.add_argument("--sounding", default="yanai", choices=["yanai", "jordan"])
    a = ap.parse_args()
    SOUNDING = a.sounding
    DATA = os.path.join(ROOT, "output", SOUNDING, "data")
    FIGS = os.path.join(ROOT, "output", SOUNDING, "figs")
    C.set_sounding(SOUNDING)                                     # fig12 and aux01 use the base state
    os.makedirs(FIGS, exist_ok=True)
    jobs = a.jobs or ["fig01", "fig02", "fig03", "fig04", "fig05", "fig06", "fig07", "fig08", "fig09",
                            "fig10", "fig11", "fig12", "aux01", "aux02", "aux03", "aux04", "aux05", "aux06",
                            "aux07", "aux08", "aux09", "summary"]
    table = {
        "fig06": lambda: fig06_10(("B400", "B500", "B600"), "fig06.png",
                                  "Fig. 6  system efficiency and kinetic energy:\nvertical heating distribution"),
        "fig10": lambda: fig06_10(("B500", "R100", "R150", "R200"), "fig10.png",
                                  "Fig. 10  system efficiency and kinetic energy:\nhorizontal heating distribution"),
        "aux01": aux01_initial_state, "aux02": aux02_heating, "aux03": aux03_plan_view_PE, "aux04": aux04_PE_sections,
        "aux05": aux05_transformed_grid, "aux06": aux06_pv, "aux07": aux07_eta_heating_overlap, "aux08": aux08_checks,
        "aux09": aux09_plan_view_balanced, "summary": summary,
    }
    for j in jobs:
        (table.get(j) or globals()[j])()

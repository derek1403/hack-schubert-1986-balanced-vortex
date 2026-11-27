"""Recover the Marshall Islands N^2(z) used by HS86 from their Fig. 12.

The paper never tabulates its sounding (Yanai et al. 1973, Marshall Islands mean),
but Fig. 12 shows what it implies on the model's own 1-km grid: the first five
vertical normal modes Z_m and their phase speeds c_m.  The modes solve
S Z = c^2 D Z, where D depends only on rho(z) and S only on the half-level
N^2 = (g/theta0) d theta/dz -- the only thing the balanced model sees of the sounding.

What we fit (everything that does NOT depend on how the paper normalised/weighted Z_m):
  * c_1..c_5 from the table in Fig. 12                         (sigma 0.3 %, printed to 0.1 m/s)
  * the 10 interior zero crossings of modes 2-5 read off the Z = 0 line of the scan
                                                                (sigma 0.1 km)
  * weak curvature penalty on log N^2 below 14 km                (removes the 2dz null mode)
Unknowns: 15 half-level N^2 values.  Amplitudes of Z_m are NOT used: the paper's curves keep
|Z| ~ 3 at all heights for every mode, i.e. a normalisation/weighting we cannot reproduce
(tried s (rho0/rho)^a: fits mode 1, fails modes 3-5).

  python tools/fit_sounding_from_fig12.py   (needs paper_figs/fig12.png, see scripts/crop_paper_figs.py)
      -> output/fig12_fit/{fitted_sounding.npz, fitted_sounding_conly.npz, fit_check.png, fitted_sounding.png}

RESULT (a pitfall, kept on purpose): the five c_m can be matched, but N^2 is not unique, and
matching the mode zeros as well needs an impossible N^2 = 7.5e-4 s^-2 in the lowest km.  The
real Marshall Islands sounding (hs86/data, from Yanai et al. 1973 Fig. 9) differs in detail
from the c_m-only fit.  Use the Yanai sounding, not this inversion.
"""
import itertools
import os
import sys

import numpy as np
from scipy.optimize import least_squares

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
HERE = os.path.join(ROOT, "output", "fig12_fit")
os.makedirs(HERE, exist_ok=True)
sys.path.insert(0, ROOT)
from hs86 import common as C                                     # noqa: E402
import matplotlib                                                # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402

C_PAPER = np.array([52.7, 31.1, 21.8, 16.3, 13.4])
NM = 5
ZL = np.arange(16) * 1000.0                     # integer levels 0..15 km (theta levels)
ZH = ZL[:-1] + 500.0                            # half levels (N^2)
SIG_C, SIG_ZERO, W_SMOOTH = 0.003, 0.1, 0.5

# pixel calibration from the tick marks of paper_figs/fig12.png
X0, PX_PER_UNIT = 344.0, 59.75                  # Z = 0 at x = 344 px, ticks every 59.75 px
Y0, PX_PER_KM = 490.0, 29.667                   # z = 0 at y = 490 px


def read_zero_crossings():
    """Heights (km) where curves cross the Z = 0 axis line: mean of the columns 6 px either side."""
    im = plt.imread(os.path.join(ROOT, "paper_figs", "fig12.png")).mean(2)
    dark = im < 0.55
    cols = []
    for x in (338, 350):
        ys = np.nonzero(dark[48:486, x])[0] + 48
        runs = np.split(ys, np.nonzero(np.diff(ys) > 1)[0] + 1)
        z = np.array([(Y0 - r.mean()) / PX_PER_KM for r in runs if len(r)])
        cols.append(z[(z > 0.6) & (z < 14.4)])                   # drop the two end points (0, 15 km)
    a, b = cols
    assert len(a) == len(b) == 10, (a, b)
    return np.sort(0.5 * (a + b))


def theta_from_n2(n2h):
    """theta on integer levels, consistent with base_rhoq: (g/THETA0) d theta/dz = N^2."""
    th0 = float(C.sounding()[2][0])
    return th0 + np.concatenate([[0.0], np.cumsum(n2h * 1000.0 * C.THETA0 / C.G)])


def modes(n2h):
    C.set_sounding("table", z_tab=ZL, theta_tab=theta_from_n2(n2h))
    vm = C.vertical_modes()
    return vm["c"][:NM], vm["Z"][:, :NM]                         # rows: z = 1..14 km


def zeros_of(Z):
    """Interior zero crossings (km) of each column, linear between integer levels."""
    out = []
    for m in range(Z.shape[1]):
        col = Z[:, m]
        zs = [k + 1 + col[k] / (col[k] - col[k + 1]) for k in range(len(col) - 1) if col[k] * col[k + 1] < 0]
        out.append(np.array(zs))
    return out


def assign(obs, pred):
    """Split the 10 observed crossings into modes 2-5 (1, 2, 3, 4 each) closest to the prediction."""
    best = None
    idx = range(10)
    for g2 in itertools.combinations(idx, 1):
        r1 = [i for i in idx if i not in g2]
        for g3 in itertools.combinations(r1, 2):
            r2 = [i for i in r1 if i not in g3]
            for g4 in itertools.combinations(r2, 3):
                g5 = tuple(i for i in r2 if i not in g4)
                groups = (g2, g3, g4, g5)
                cost = sum(((obs[list(g)] - pred[m + 1]) ** 2).sum() for m, g in enumerate(groups))
                if best is None or cost < best[0]:
                    best = (cost, groups)
    return [obs[list(g)] for g in best[1]]


def residuals(lg, target):
    c, Z = modes(np.exp(lg))
    pz = zeros_of(Z)
    r = [(c / C_PAPER - 1.0) / SIG_C]
    for m in range(1, NM):
        r.append(np.full(m, 50.0) if len(pz[m]) != m else (pz[m] - target[m - 1]) / SIG_ZERO)
    r.append(W_SMOOTH * np.diff(lg[:14], 2) / 0.1)
    return np.concatenate(r)


def fit_c_only(n2j, w_prior=1.0):
    """Physically regularised variant: match c_1..c_5 only, stay smooth and close to Jordan."""
    def res(lg):
        c, _ = modes(np.exp(lg))
        return np.concatenate([(c / C_PAPER - 1.0) / SIG_C, 2.0 * np.diff(lg[:14], 2) / 0.1,
                               w_prior * (lg - np.log(n2j)) / 0.1])
    lg = least_squares(res, np.log(n2j), x_scale="jac", max_nfev=2000).x
    n2h = np.exp(lg)
    c, _ = modes(n2h)
    np.savez(os.path.join(HERE, "fitted_sounding_conly.npz"), z=ZL, theta=theta_from_n2(n2h), n2h=n2h, zh=ZH,
             c=c, c_paper=C_PAPER, n2h_jordan=n2j)
    print("c-only fit: c =", c.round(2), " N2 (1e-4):", (n2h * 1e4).round(2))
    return n2h


def main():
    obs = read_zero_crossings()
    C.set_sounding("jordan")
    n2j = C.base_rhoq()
    cj, Zj = modes(n2j)
    target = assign(obs, zeros_of(Zj))
    print("observed zero crossings (km):", obs.round(2))
    for m, t in enumerate(target):
        print(f"  mode {m + 2}: paper {t.round(2)}   Jordan {zeros_of(Zj)[m + 1].round(2)}")
    lg = np.log(n2j)
    for it in range(5):
        sol = least_squares(residuals, lg, args=(target,), x_scale="jac", max_nfev=2000)
        lg = sol.x
        c, Z = modes(np.exp(lg))
        new = assign(obs, zeros_of(Z))
        same = all(np.allclose(a, b) for a, b in zip(new, target))
        print(f"iter {it}: c = {c.round(2)}, cost {sol.cost:.2f}, assignment {'stable' if same else 'changed'}")
        target = new
        if same:
            break
    n2h = np.exp(lg)
    c, Z = modes(n2h)
    zf = zeros_of(Z)
    n2c = fit_c_only(n2j)
    zc = zeros_of(modes(n2c)[1])
    for m in range(1, NM):
        print(f"  mode {m + 1}: zeros of c-only fit {zc[m].round(2)}")
    for m in range(1, NM):
        print(f"  mode {m + 1}: fitted zeros {zf[m].round(2)}  paper {target[m - 1].round(2)}")
    th = theta_from_n2(n2h)
    thj = theta_from_n2(n2j)
    np.savez(os.path.join(HERE, "fitted_sounding.npz"), z=ZL, theta=th, n2h=n2h, zh=ZH, c=c,
             c_paper=C_PAPER, c_jordan=cj, n2h_jordan=n2j, zeros_paper=np.concatenate(target),
             zeros_fit=np.concatenate(zf[1:]))
    C.set_sounding("jordan")
    print("half-level N2 (1e-4 s-2):  z  fitted  Jordan")
    for z, a, b in zip(ZH / 1e3, n2h * 1e4, n2j * 1e4):
        print(f"   {z:5.1f}  {a:6.3f}  {b:6.3f}")
    print("c fitted", c.round(2), "paper", C_PAPER, "Jordan", cj.round(2))

    # ---- check figure: zeros on the scan + mode shapes (own normalisation)
    im = plt.imread(os.path.join(ROOT, "paper_figs", "fig12.png"))
    cols = ["#e34948", "#2a78d6", "#1baf7a", "#eda100", "#9d4edd"]
    fig, axs = plt.subplots(1, 3, figsize=(17, 6.2), gridspec_kw=dict(width_ratios=[1.25, 1, 1]))
    axs[0].imshow(im, cmap="gray")
    for m in range(1, NM):
        axs[0].plot(np.full(m, X0 + 14 + 6 * m), Y0 - PX_PER_KM * target[m - 1], "o", ms=7, mfc="none",
                    mec=cols[m], mew=2, label=f"mode {m + 1}: o paper, x fitted")
        axs[0].plot(np.full(m, X0 - 14 - 6 * m), Y0 - PX_PER_KM * zf[m], "x", ms=7, color=cols[m], mew=2)
    axs[0].set_xlim(90, 680); axs[0].set_ylim(500, 30); axs[0].axis("off")
    axs[0].legend(loc="lower right", fontsize=7)
    axs[0].set_title("HS86 Fig. 12 scan: o = zeros read off the scan (right of axis)\n"
                     "x = zeros of the fitted modes (left of axis)", fontsize=9)
    for ax, ZZ, cc, ttl in ((axs[1], Zj, cj, "Jordan (1958)"), (axs[2], Z, c, "fitted to Fig. 12")):
        for m in range(NM):
            col = np.concatenate([[0], ZZ[:, m] / np.abs(ZZ[:, m]).max() * 3, [0]])
            ax.plot(col, ZL / 1e3, "-", color=cols[m], lw=1.6, label=f"m={m + 1}, c={cc[m]:.1f}")
        ax.axvline(0, color="k", lw=0.6)
        ax.set_ylim(0, 15); ax.set_xlim(-3.6, 3.6); ax.set_ylabel("z (km)")
        ax.set_title(f"{ttl}: modes (each scaled to max 3)", fontsize=9)
        ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fit_check.png"), dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(9, 5), sharey=True)
    axs[0].step(np.concatenate([n2h, [n2h[-1]]]) * 1e4, ZL / 1e3, where="post", color="#eb6834", lw=2,
                label="fitted to c_m + mode zeros")
    axs[0].step(np.concatenate([n2c, [n2c[-1]]]) * 1e4, ZL / 1e3, where="post", color="#2a78d6", lw=1.8,
                label="fitted to c_m only (smooth, near Jordan)")
    axs[0].step(np.concatenate([n2j, [n2j[-1]]]) * 1e4, ZL / 1e3, where="post", color="#52514e", lw=1.4,
                ls="--", label="Jordan (1958), used so far")
    axs[0].set_xlabel("N$^2$ on model half levels (10$^{-4}$ s$^{-2}$)"); axs[0].set_ylabel("pseudo-height z (km)")
    axs[0].legend(fontsize=8, loc="upper left")
    axs[1].plot(th, ZL / 1e3, "o-", color="#eb6834", lw=2, ms=4, label="c + zeros")
    axs[1].plot(theta_from_n2(n2c), ZL / 1e3, "o-", color="#2a78d6", lw=1.6, ms=3, label="c only")
    axs[1].plot(thj, ZL / 1e3, "o--", color="#52514e", lw=1.4, ms=3, label="Jordan")
    axs[1].set_xlabel("θ (K)"); axs[1].legend(fontsize=8)
    for a in axs:
        a.grid(True, color="#e6e5e0"); a.set_ylim(0, 15)
    fig.suptitle("Base-state stratification recovered from HS86 Fig. 12 (c_m + mode zeros)", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fitted_sounding.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()

"""Run the experiments of Hack & Schubert (1986).

  python scripts/run_experiments.py                       # all, Yanai (1973) sounding  (~1-2 min)
  python scripts/run_experiments.py --sounding jordan     # all, Jordan (1958) sounding
  python scripts/run_experiments.py B500 PE_nl            # selected experiments

Output: output/<sounding>/data/<experiment>.npz.  With --sounding yanai the primitive-equation
runs use 'yanai_pe' (one vertical 1-2-1 pass), see hs86/data/yanai1973_marshall_islands.csv.
"""
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
from hs86 import common                            # noqa: E402
from hs86.common import Heating                    # noqa: E402
from hs86.balanced import BalancedModel            # noqa: E402
from hs86.pe import PEModel                        # noqa: E402

SOUNDING = "yanai"
T_END = 120 * 3600.0

# name: (model, heating kwargs, model kwargs[, base-state sounding kwargs])
EXPERIMENTS = {
    # section 1: primitive-equation model, 500 hPa heating at the centre
    "PE_lin": ("pe", dict(peak=500), dict(linear=True)),
    "PE_nl": ("pe", dict(peak=500), dict(linear=False)),
    "PE_nl_kh100": ("pe", dict(peak=500), dict(linear=False, kh=100.0)),
    # section 4a/b: balanced model, vertical heating distribution
    "B400": ("bal", dict(peak=400), {}),
    "B500": ("bal", dict(peak=500), {}),
    "B600": ("bal", dict(peak=600), {}),
    # section 4c: balanced model, ring heating (500 hPa vertical profile)
    "R100": ("bal", dict(peak=500, kind="ring", r0=100.0e3), {}),
    "R150": ("bal", dict(peak=500, kind="ring", r0=150.0e3), {}),
    "R200": ("bal", dict(peak=500, kind="ring", r0=200.0e3), {}),
    # convergence check: doubled resolution in R and Z
    "B500_hires": ("bal", dict(peak=500), dict(I=100, J=30, dR=10.0e3, dZ=500.0)),
    # base-state sensitivity: uniform tropospheric N^2 (always this sounding, whatever --sounding is)
    "B400_uniN2": ("bal", dict(peak=400), {}, dict(kind="uniform", n2_trop=1.2e-4)),
    "B500_uniN2": ("bal", dict(peak=500), {}, dict(kind="uniform", n2_trop=1.2e-4)),
    "B600_uniN2": ("bal", dict(peak=600), {}, dict(kind="uniform", n2_trop=1.2e-4)),
}


def run_balanced(name, hkw, mkw):
    m = BalancedModel(Heating(**hkw), **mkw)
    dt = 600.0 if m.dR >= 20.0e3 else 300.0
    nstep = int(round(T_END / dt))
    per_h = int(round(3600.0 / dt))
    ts = {k: [] for k in ("t", "vmax", "rmw", "eta_bar", "C", "C38", "H", "K", "q_clipped")}
    snaps = {k: [] for k in ("r", "v", "eta", "theta", "psi", "Qcp", "r_th", "q")}
    for n in range(nstep + 1):
        if n % per_h == 0:
            d = m.diagnostics()
            for k in ts:
                ts[k].append(d[k])
            for k in snaps:
                snaps[k].append(d[k].astype(np.float32))
        if n < nstep:
            m.step(dt)
    out = {k: np.array(v) for k, v in ts.items()}
    out.update({"snap_" + k: np.array(v) for k, v in snaps.items()})
    out.update(R=m.R, Rh=m.Rh, z=m.z, zh=m.zh, rho=m.rho, rho_h=m.rho_h,
               I=m.I, J=m.J, dR=m.dR, dZ=m.dZ, label=m.heat.label)
    return out


def run_pe(name, hkw, mkw):
    m = PEModel(Heating(**hkw), **mkw)
    dt = 60.0
    nstep = int(round(T_END / dt))
    per_h = int(round(3600.0 / dt))
    ts = {k: [] for k in ("t", "ps0", "vmax", "rmw")}
    snaps = {k: [] for k in ("u", "v", "th", "w", "ps")}
    snap_t = []
    for n in range(nstep + 1):
        if n % per_h == 0:
            d = m.diagnostics()
            for k in ts:
                ts[k].append(d[k])
            if n % (6 * per_h) == 0:
                snap_t.append(m.t)
                for k in snaps:
                    snaps[k].append(d[k][:300].astype(np.float32))   # keep r < 1500 km
        if n < nstep:
            m.step(dt)
    out = {k: np.array(v) for k, v in ts.items()}
    out.update({"snap_" + k: np.array(v) for k, v in snaps.items()})
    out.update(snap_t=np.array(snap_t), rc=m.rc[:300], rf=m.rf[:301], zc=m.zc, zf=m.zf,
               linear=m.linear, kh=m.kh, label=m.heat.label)
    return out


def job(args):
    name, sounding, data = args
    kind, hkw, mkw, *snd = EXPERIMENTS[name]
    if snd:
        common.set_sounding(**snd[0])
    else:                                          # workers are reused: always reset
        common.set_sounding("yanai_pe" if (sounding == "yanai" and kind == "pe") else sounding)
    t0 = time.time()
    out = (run_pe if kind == "pe" else run_balanced)(name, hkw, mkw)
    np.savez_compressed(os.path.join(data, f"{name}.npz"), **out)
    msg = f"{name:12s} done in {time.time() - t0:5.0f} s: vmax(120h)={out['vmax'][-1]:5.2f} m/s, RMW={out['rmw'][-1] / 1e3:5.1f} km"
    if kind == "bal":
        msg += f", eta_bar={100 * out['eta_bar'][-1]:.2f} %, K={out['K'][-1] / 1e14:.0f}e14 J, max q-clip={out['q_clipped'].max()}"
    else:
        msg += f", ps0={out['ps0'][-1]:.1f} hPa"
    print(msg, flush=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("names", nargs="*", help="experiments (default: all)")
    ap.add_argument("--sounding", default=SOUNDING, choices=["yanai", "jordan"])
    ap.add_argument("--procs", type=int, default=10)
    a = ap.parse_args()
    data = os.path.join(ROOT, "output", a.sounding, "data")
    os.makedirs(data, exist_ok=True)
    names = a.names or list(EXPERIMENTS)
    with Pool(min(len(names), a.procs)) as pool:
        pool.map(job, [(n, a.sounding, data) for n in names])

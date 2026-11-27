"""Transformed Eliassen balanced vortex model in potential-radius space (R, Z).

Hack & Schubert (1986) section 2 and Appendix; Schubert & Hack (1983).

Grid (Fig. 11): R_i = i dR (i = 0..I), Z_j = j dZ (j = 0..J)
    psi*, chi*            at (i,     j)      i = 1..I, j = 1..J-1 unknowns
    theta, w*, eta        at (i+1/2, j)
    r (as r^2), u*, s     at (i,     j+1/2)
    zeta, q               at (i+1/2, j+1/2)

Only r(R, Z, T) is prognostic (Eq. 2.7, A6).  theta comes from thermal wind
(A1), integrated inward from the outermost theta column, which is predicted
with the thermodynamic equation (2.10).  The lateral boundary condition at
R = I dR is the modal far-field condition (A15)-(A16).

Derivations of every equation used here:
  transformed system (2.6)-(2.10)  https://derek1403.github.io/hack-schubert-1986-balanced-vortex/potential-radius-coordinates/
  Eliassen equation (2.26)-(2.27)  https://derek1403.github.io/hack-schubert-1986-balanced-vortex/transverse-circulation/
  efficiency (3.1)-(3.15)          https://derek1403.github.io/hack-schubert-1986-balanced-vortex/energetics/
  boundary (A7)-(A16)              https://derek1403.github.io/hack-schubert-1986-balanced-vortex/far-field-boundary/
  discrete model (A1)-(A6)         https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from .common import (G, CP, THETA0, F0, HS, rho_of_z, theta_bar, base_rhoq,
                     vertical_modes, vertical_grid, exner)


class BalancedModel:
    def __init__(self, heating, I=50, J=15, dR=20.0e3, dZ=1000.0, f=F0, q_floor=0.02):
        self.heat, self.I, self.J, self.dR, self.dZ, self.f = heating, I, J, dR, dZ, f
        self.q_floor = q_floor
        self.R = np.arange(I + 2) * dR                   # 0..I+1 (I+1 is the ghost column)
        self.Rh = (np.arange(I + 1) + 0.5) * dR          # theta columns 0..I (I is outside)
        self.z, self.zh = vertical_grid(J, dZ)
        self.rho = rho_of_z(self.z)
        self.rho_h = rho_of_z(self.zh)
        self.th_bar = theta_bar(self.z)
        self.rhoq_base = base_rhoq(J, dZ)                # (J,) at half levels
        self.q_base_h = self.rhoq_base / self.rho_h
        # far-field boundary operator (A16), sign corrected: psi_{I+1} = Bmat psi_I
        # https://derek1403.github.io/hack-schubert-1986-balanced-vortex/far-field-boundary/#eq-a16
        m = vertical_modes(J, dZ, f, rhat=self.R[I])
        P = (m["Z"] * m["lam"][None, :]) @ (m["Z"].T @ m["D"])   # sum_m lam_m Z_m Z_m^T D
        self.Bmat = (self.R[I] / self.R[I + 1]) * (np.eye(J - 1) - dR * P)
        self.modes = m
        self.n = I * (J - 1)
        self.reset()

    # ------------------------------------------------------------------ state
    def reset(self):
        I, J = self.I, self.J
        r2 = np.repeat((self.R[:I + 1] ** 2)[:, None], J, axis=1)   # rest: r = R
        th_out = self.th_bar.copy()
        self.state = (r2, th_out)
        self.t = 0.0

    def idx(self, i, j):
        return (i - 1) * (self.J - 1) + (j - 1)

    # -------------------------------------------------------------- diagnose
    def diagnose(self, state):
        r2, th_out = state
        I, J, dR, dZ, f = self.I, self.J, self.dR, self.dZ, self.f
        R = self.R
        d = {}
        r2inv = np.zeros_like(r2)
        r2inv[1:] = 1.0 / r2[1:]
        # theta at (i+1/2, j), i = 0..I  (column I lies just outside R = I dR)
        th = np.empty((I + 1, J + 1))
        th[:, 0], th[:, J] = self.th_bar[0], self.th_bar[J]
        th[I - 1, 1:J] = th_out[1:J]
        c = f ** 2 * THETA0 * dR / (2 * G * dZ)
        dinv = r2inv[:, 1:] - r2inv[:, :-1]                      # (I+1, J-1) at interior j
        th[I, 1:J] = th[I - 1, 1:J] + c * R[I] ** 3 * dinv[I]
        inc = c * R[1:I, None] ** 3 * dinv[1:I]                  # A1, integrated inward
        th[:I - 1, 1:J] = th[I - 1, 1:J] - np.cumsum(inc[::-1], axis=0)[::-1]   # https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-a1
        d["theta"] = th
        # zeta at (i+1/2, j+1/2), i = 0..I-1
        dr2 = np.diff(r2, axis=0)                                # (I, J)
        dR2 = np.diff(R[:I + 1] ** 2)[:, None]
        zeta = f * dR2 / dr2
        d["zeta"] = zeta
        # q at (i+1/2, j+1/2)
        rhoq = zeta / f * G / THETA0 * np.diff(th[:I], axis=1) / dZ
        q = rhoq / self.rho_h[None, :]
        floor = self.q_floor * self.q_base_h[None, :]
        d["q_clipped"] = int(np.sum(q < floor))
        d["q"] = np.maximum(q, floor)
        # s at (i, j+1/2), i = 1..I
        s = np.zeros_like(r2)
        s[1:] = f ** 2 * R[1:I + 1, None] ** 4 / (self.rho_h[None, :] * r2[1:] ** 2)
        d["s"] = s
        # physical r at theta points (i+1/2, j), interior j; used for Q(r, z)
        rr = np.sqrt(r2)
        r_th = np.empty((I + 1, J + 1))
        rc = 0.5 * (rr[:-1] + rr[1:])                            # (I, J) at (i+1/2, j+1/2)
        r_th[:I, 1:J] = 0.5 * (rc[:, :-1] + rc[:, 1:])
        r_th[:I, 0], r_th[:I, J] = rc[:, 0], rc[:, -1]
        r_th[I] = self.Rh[I] + (r_th[I - 1] - self.Rh[I - 1])
        d["r_th"] = r_th
        # heating at theta points = exact area mean over the physical annulus
        # spanned by the R-cell (the cell can be very wide where zeta -> 0)
        # https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-7b
        r2e = np.empty((I + 1, J + 1))
        r2e[:, 1:J] = 0.5 * (r2[:, :-1] + r2[:, 1:])
        r2e[:, 0], r2e[:, J] = r2[:, 0], r2[:, -1]
        re = np.sqrt(r2e)
        qcp = np.empty((I + 1, J + 1))
        qcp[:I] = self.heat.qcp_cell(re[:-1], re[1:], self.z[None, :])
        qcp[I] = self.heat.qcp(r_th[I], self.z)
        d["Qcp"] = qcp
        d["Qth"] = qcp / exner(self.z)[None, :]                  # theta tendency, K/s
        return d

    # ------------------------------------------------------------ operator L*
    def build_operator(self, d):
        """L* of (2.27) on the staggered grid; https://derek1403.github.io/hack-schubert-1986-balanced-vortex/transverse-circulation/#eq-2-27"""
        I, J, dR, dZ = self.I, self.J, self.dR, self.dZ
        R, Rh = self.R, self.Rh
        q, s = d["q"], d["s"]
        qj = np.empty((I + 1, J - 1))                            # q at (i+1/2, j), interior j
        qj[:I] = 0.5 * (q[:, :-1] + q[:, 1:])
        qj[I] = 0.5 * (self.q_base_h[:-1] + self.q_base_h[1:])
        ii, jj = np.meshgrid(np.arange(1, I + 1), np.arange(1, J), indexing="ij")
        k = self.idx(ii, jj)
        Cp = qj[1:] / (Rh[1:, None] * dR ** 2)                   # (I, J-1), i = 1..I
        Cm = qj[:-1] / (Rh[:-1, None] * dR ** 2)
        Sp = s[1:, 1:] / dZ ** 2                                  # s at j+1/2
        Sm = s[1:, :-1] / dZ ** 2                                 # s at j-1/2
        Ri = R[1:I + 1, None]
        rows = [k.ravel()]
        cols = [k.ravel()]
        vals = [(-(Cp + Cm) * Ri - Sp - Sm).ravel()]
        m = ii > 1                                                # psi_{i-1}
        rows.append(k[m]); cols.append(self.idx(ii[m] - 1, jj[m])); vals.append((Cm * R[:I, None])[m])
        m = ii < I                                                # psi_{i+1}
        rows.append(k[m]); cols.append(self.idx(ii[m] + 1, jj[m])); vals.append((Cp * R[2:I + 2, None])[m])
        m = jj < J - 1                                            # psi_{j+1}
        rows.append(k[m]); cols.append(self.idx(ii[m], jj[m] + 1)); vals.append(Sp[m])
        m = jj > 1                                                # psi_{j-1}
        rows.append(k[m]); cols.append(self.idx(ii[m], jj[m] - 1)); vals.append(Sm[m])
        # ghost column I+1 eliminated with the far-field condition (A16)
        kI = k[-1]
        blk = Cp[-1][:, None] * R[I + 1] * self.Bmat
        rows.append(np.repeat(kI, J - 1)); cols.append(np.tile(kI, J - 1)); vals.append(blk.ravel())
        A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(self.n, self.n))
        return splu(A)

    def unpack(self, x):
        I, J = self.I, self.J
        psi = np.zeros((I + 2, J + 1))
        psi[1:I + 1, 1:J] = x.reshape(I, J - 1)
        psi[I + 1, 1:J] = self.Bmat @ psi[I, 1:J]
        return psi

    def solve(self, lu, field_th):
        """Solve L* x = (g/theta0) d(field)/dR, field given at theta points (I+1, J+1)."""
        rhs = G / THETA0 * (field_th[1:, 1:-1] - field_th[:-1, 1:-1]) / self.dR
        return self.unpack(lu.solve(rhs.ravel()))

    # ------------------------------------------------------------- tendency
    def tendency(self, state, return_diag=False):
        r2, th_out = state
        I, J, dR, dZ = self.I, self.J, self.dR, self.dZ
        d = self.diagnose(state)
        lu = self.build_operator(d)
        psi = self.solve(lu, d["Qth"])
        # (2.7)/(A6), corrected: d(r^2)/dT = 2 R u* = -(2R/rho) dpsi/dZ
        # https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-a6
        dr2 = np.zeros_like(r2)
        dr2[1:] = -2 * self.R[1:I + 1, None] / self.rho_h[None, :] * np.diff(psi[1:I + 1], axis=1) / dZ
        # outer theta column (2.10): dtheta/dT = Q - (theta0/g) q (rho w*)
        ii = I - 1
        rhow = (self.R[ii + 1] * psi[ii + 1] - self.R[ii] * psi[ii]) / (self.Rh[ii] * dR)
        qj = 0.5 * (d["q"][ii, :-1] + d["q"][ii, 1:])
        dth = np.zeros_like(th_out)
        dth[1:J] = d["Qth"][ii, 1:J] - THETA0 / G * qj * rhow[1:J]
        if return_diag:
            d["psi"], d["lu"] = psi, lu
            return (dr2, dth), d
        return dr2, dth

    def step(self, dt):
        """Classical RK4."""
        s0 = self.state
        add = lambda s, k, a: (s[0] + a * k[0], s[1] + a * k[1])
        k1 = self.tendency(s0)
        k2 = self.tendency(add(s0, k1, dt / 2))
        k3 = self.tendency(add(s0, k2, dt / 2))
        k4 = self.tendency(add(s0, k3, dt))
        self.state = tuple(s0[n] + dt / 6 * (k1[n] + 2 * k2[n] + 2 * k3[n] + k4[n]) for n in range(2))
        self.t += dt

    # ---------------------------------------------------------- diagnostics
    def diagnostics(self):
        """Fields and integrals of section 3 at the current time."""
        (dr2t, dtht), d = self.tendency(self.state, return_diag=True)
        r2, th_out = self.state
        I, J, dR, dZ, f = self.I, self.J, self.dR, self.dZ, self.f
        R, Rh, z = self.R, self.Rh, self.z
        psi, th = d["psi"], d["theta"]
        chi = self.solve(d["lu"], th)                            # (3.9)
        # rho eta* at (i+1/2, j)   (3.12)  https://derek1403.github.io/hack-schubert-1986-balanced-vortex/energetics/#eq-3-12
        Rchi = R[:, None] * chi
        rho_eta_s = (Rchi[1:I + 1] - Rchi[:I]) / (Rh[:I, None] * dR) / (CP * THETA0 / G - z[None, :])
        eta_s = rho_eta_s / self.rho[None, :]
        # zeta at integer levels from the mean of dr^2 (keeps C exact in both spaces)
        dr2 = np.diff(r2, axis=0)
        dr2_j = np.empty((I, J + 1))
        dr2_j[:, 1:J] = 0.5 * (dr2[:, :-1] + dr2[:, 1:])
        dr2_j[:, 0], dr2_j[:, J] = dr2[:, 0], dr2[:, -1]
        dR2 = np.diff(R[:I + 1] ** 2)[:, None]
        zeta_j = f * dR2 / dr2_j
        eta = zeta_j / f * eta_s                                 # (3.13)
        Qheat = CP * d["Qcp"][:I]                                # bold Q, W/kg
        w_z = np.full(J + 1, dZ); w_z[[0, -1]] = dZ / 2          # trapezoid in Z
        dA = 0.5 * dr2_j * w_z[None, :]                          # r dr dz
        H = np.sum(Qheat * self.rho[None, :] * dA)               # (3.5)
        C = np.sum(eta * Qheat * self.rho[None, :] * dA)         # (3.14)
        # C from (3.8) as an independent check
        dthdR = (th[1:I + 1] - th[:I]) / dR                      # at (i, j), i = 1..I
        C38 = -np.sum(psi[1:I + 1] * G / THETA0 * dthdR * R[1:I + 1, None] * w_z[None, :] * dR)
        # tangential wind v at (i, j+1/2)  from  r v + f r^2/2 = f R^2/2
        rr = np.sqrt(r2)
        v = np.zeros_like(r2)
        v[1:] = f * (R[1:I + 1, None] ** 2 - r2[1:]) / (2 * rr[1:])
        # (3.4), integrated exactly inside each cell: zeta is constant there, so
        # M = a + (zeta/2) r^2  and  v = a/r + (zeta - f) r / 2   (https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-7c)
        s1, s2 = r2[:-1], r2[1:]
        b = 0.5 * f * dR2 / dr2
        a = 0.5 * f * R[:I, None] ** 2 - b * s1
        c_ = b - 0.5 * f
        log_term = np.where(s1 > 0, a ** 2 * np.log(np.maximum(s2, 1.0) / np.maximum(s1, 1.0)), 0.0)
        ke = 0.25 * (log_term + 2 * a * c_ * (s2 - s1) + 0.5 * c_ ** 2 * (s2 ** 2 - s1 ** 2))
        K = np.sum(ke * self.rho_h[None, :] * dZ)
        vmax_i = int(np.argmax(v[:, 0]))
        rmw = rr[vmax_i, 0]
        if 1 <= vmax_i < I:                                      # parabolic refinement
            y0, y1, y2 = v[vmax_i - 1, 0], v[vmax_i, 0], v[vmax_i + 1, 0]
            den = y0 - 2 * y1 + y2
            if den < 0:
                off = 0.5 * (y0 - y2) / den
                rmw = np.interp(vmax_i + off, np.arange(I + 1), rr[:, 0])
        return dict(t=self.t, r=rr, v=v, theta=th[:I], psi=psi, chi=chi, eta=eta,
                    eta_s=eta_s, zeta=d["zeta"], q=d["q"], r_th=d["r_th"][:I],
                    Qcp=d["Qcp"][:I], H=H, C=C, C38=C38,
                    K=K, eta_bar=C / H, vmax=v[:, 0].max(), rmw=rmw,
                    q_clipped=d["q_clipped"])

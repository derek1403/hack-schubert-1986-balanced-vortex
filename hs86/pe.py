"""Axisymmetric f-plane hydrostatic primitive-equation model in pseudo-height,
Eqs. (1.1)-(1.5) of Hack & Schubert (1986).
Derivation: https://derek1403.github.io/hack-schubert-1986-balanced-vortex/pseudo-height/

linear=True drops the underlined terms of (1.1)-(1.5): all advection, the
curvature terms v/r, and replaces w d(ln theta)/dz by w d(ln theta_bar)/dz.

Differences from the paper's PE model (18-level sigma model of Hack 1980):
  * pseudo-height (p) coordinate with w = 0 at z = 0 and at the lid (15 km).
    The external mode is filtered (rigid lid); the barotropic pressure that
    keeps the mass-weighted vertical mean of u zero is diagnosed each step and
    gives the surface-pressure change  dp_s = rho(0) * phi'(z = 0).
  * outgoing gravity waves are absorbed by a sponge (r > 2500 km) instead of
    the radiation condition of Hack & Schubert (1981).
  * a weak horizontal diffusion K_h keeps the inviscid run smooth.

Grid (radial C-grid, vertical Charney-Phillips):
  u        at faces   r_f = i dr          (i = 0..N), full levels z_k
  v, phi   at centres r_c = (i+1/2) dr    (i = 0..N-1), full levels z_k = (k+1/2) dz
  theta', w at centres, interfaces z_f = k dz (k = 0..K)
"""
import numpy as np

from .common import G, THETA0, F0, rho_of_z, theta_bar, n2_bar, PS_ENV


class PEModel:
    def __init__(self, heating, linear=False, N=800, K=30, dr=5.0e3, dz=500.0, f=F0,
                 kh=500.0, sponge_r=2500.0e3, sponge_tau=1800.0):
        self.heat, self.linear, self.N, self.K, self.dr, self.dz, self.f = heating, linear, N, K, dr, dz, f
        self.kh = kh
        self.rf = np.arange(N + 1) * dr
        self.rc = (np.arange(N) + 0.5) * dr
        self.zc = (np.arange(K) + 0.5) * dz
        self.zf = np.arange(K + 1) * dz
        self.rhoc = rho_of_z(self.zc)
        self.rhof = rho_of_z(self.zf)
        self.dthbar = n2_bar(self.zf) * THETA0 / G                 # d theta_bar / dz
        self.Qth = heating.qtheta(self.rc[:, None], self.zf[None, :])
        self.Qth[:, [0, K]] = 0.0
        rmax = N * dr

        def nu(r):
            x = np.clip((r - sponge_r) / (rmax - sponge_r), 0, 1)
            return x ** 2 / sponge_tau

        self.nu_f = nu(self.rf)[1:-1, None]
        self.nu_c = nu(self.rc)[:, None]
        self.u = np.zeros((N + 1, K))
        self.v = np.zeros((N, K))
        self.th = np.zeros((N, K + 1))
        self.t = 0.0

    # ------------------------------------------------------------------
    def tendency(self, u, v, th):
        N, K, dr, dz, f = self.N, self.K, self.dr, self.dz, self.f
        rf, rc = self.rf, self.rc
        lin = self.linear
        # continuity -> w at interfaces
        ru = rf[:, None] * u
        div = (ru[1:] - ru[:-1]) / (rc[:, None] * dr)
        rhow = np.zeros((N, K + 1))
        rhow[:, 1:] = -np.cumsum(self.rhoc[None, :] * div, axis=1) * dz
        w = rhow / self.rhof[None, :]
        w[:, K] = 0.0
        # hydrostatic (baroclinic part of phi')
        phi = np.zeros((N, K))
        phi[:, 1:] = np.cumsum(G / THETA0 * th[:, 1:K], axis=1) * dz

        # ---- u at interior faces 1..N-1
        ri = rf[1:-1, None]
        vf = 0.5 * (v[:-1] + v[1:])
        ui = u[1:-1]
        Tu = -(phi[1:] - phi[:-1]) / dr
        if lin:
            Tu += f * vf
        else:
            Tu += (f + vf / ri) * vf
            Tu -= ui * (u[2:] - u[:-2]) / (2 * dr)
            wc = 0.5 * (w[:, :-1] + w[:, 1:])
            wfc = 0.5 * (wc[:-1] + wc[1:])
            up = np.concatenate([ui[:, :1], ui, ui[:, -1:]], axis=1)
            Tu -= wfc * (up[:, 2:] - up[:, :-2]) / (2 * dz)
        Tu += self.kh * ((u[2:] - 2 * ui + u[:-2]) / dr ** 2 + (u[2:] - u[:-2]) / (2 * dr * ri) - ui / ri ** 2)
        Tu -= self.nu_f * ui
        Mbar = (Tu * self.rhoc[None, :]).sum(1) / self.rhoc.sum()   # = d(phi_b)/dr
        Tu = Tu - Mbar[:, None]
        Tu_full = np.zeros_like(u)
        Tu_full[1:-1] = Tu

        # ---- v at centres
        uc = 0.5 * (u[:-1] + u[1:])
        vg = np.concatenate([-v[:1], v, v[-1:]], axis=0)            # odd at r = 0
        rcl = rc[:, None]
        if lin:
            Tv = -f * uc
        else:
            rv = np.concatenate([(rc[0] * v[0])[None], rc[:, None] * v, (rc[-1] * v[-1])[None]], axis=0)
            zeta_a = f + (rv[2:] - rv[:-2]) / (2 * dr * rcl)
            wc = 0.5 * (w[:, :-1] + w[:, 1:])
            vp = np.concatenate([v[:, :1], v, v[:, -1:]], axis=1)
            Tv = -uc * zeta_a - wc * (vp[:, 2:] - vp[:, :-2]) / (2 * dz)
        Tv += self.kh * ((vg[2:] - 2 * v + vg[:-2]) / dr ** 2 + (vg[2:] - vg[:-2]) / (2 * dr * rcl) - v / rcl ** 2)
        Tv -= self.nu_c * v

        # ---- theta' at centres, interior interfaces
        Tth = np.zeros_like(th)
        ti = th[:, 1:K]
        wi = w[:, 1:K]
        Tth[:, 1:K] = self.Qth[:, 1:K] - wi * self.dthbar[None, 1:K]
        if not lin:
            ucf = 0.5 * (uc[:, :-1] + uc[:, 1:])
            tg = np.concatenate([ti[:1], ti, ti[-1:]], axis=0)
            Tth[:, 1:K] -= ucf * (tg[2:] - tg[:-2]) / (2 * dr)
            Tth[:, 1:K] -= wi * (th[:, 2:] - th[:, :-2]) / (2 * dz)
        tg = np.concatenate([ti[:1], ti, ti[-1:]], axis=0)
        Tth[:, 1:K] += self.kh * ((tg[2:] - 2 * ti + tg[:-2]) / dr ** 2 + (tg[2:] - tg[:-2]) / (2 * dr * rcl))
        Tth[:, 1:K] -= self.nu_c * ti
        return Tu_full, Tv, Tth, Mbar, w, phi

    def step(self, dt):
        """Wicker-Skamarock RK3."""
        u0, v0, t0 = self.u, self.v, self.th
        u, v, t = u0, v0, t0
        for a in (1 / 3, 1 / 2, 1.0):
            Tu, Tv, Tt = self.tendency(u, v, t)[:3]
            u, v, t = u0 + a * dt * Tu, v0 + a * dt * Tv, t0 + a * dt * Tt
        self.u, self.v, self.th = u, v, t
        self.t += dt

    # ------------------------------------------------------------------
    def diagnostics(self):
        Tu, Tv, Tt, Mbar, w, phi = self.tendency(self.u, self.v, self.th)
        dr, dz = self.dr, self.dz
        phib = np.zeros(self.N)                                      # barotropic phi', = 0 at r_max
        phib[:-1] = -np.cumsum(Mbar[::-1])[::-1] * dr
        phi_sfc = phib - 0.5 * dz * G / THETA0 * 0.5 * (self.th[:, 0] + self.th[:, 1])
        ps = PS_ENV + rho_of_z(0.0) * phi_sfc / 100.0
        v0 = self.v[:, 0]
        i = int(np.argmax(v0))
        rmw = self.rc[i]
        if 0 < i < self.N - 1:
            den = v0[i - 1] - 2 * v0[i] + v0[i + 1]
            if den < 0:
                rmw = self.rc[i] + 0.5 * (v0[i - 1] - v0[i + 1]) / den * dr
        return dict(t=self.t, ps0=ps[0], ps=ps, vmax=v0.max(), rmw=rmw,
                    u=self.u.copy(), v=self.v.copy(), th=self.th.copy(), w=w, phi=phi + phib[:, None])

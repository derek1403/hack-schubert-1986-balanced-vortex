"""Shared constants, base state, heating and vertical normal modes for the
Hack & Schubert (1986, JAS 43, 1559-1573) reproduction.

Coordinates follow the paper: pseudo-height z = [1 - (p/p0)^kappa] cp*theta0/g
(Hoskins & Bretherton 1972), pseudo-density rho(z) = rho0 (p/p0)^(1-kappa).
Derivation: https://derek1403.github.io/hack-schubert-1986-balanced-vortex/pseudo-height/
"""
import os

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.linalg import eigh
from scipy.special import k0, k1

# ---------------------------------------------------------------- constants
G = 9.81
CP = 1004.0
RD = 287.0
KAPPA = RD / CP
THETA0 = 300.0
P0 = 1000.0e2                      # Pa
F0 = 5.0e-5                        # s-1, paper Appendix
HS = CP * THETA0 / G               # pseudo-height scale (30.7 km)
RHO0 = P0 / (RD * THETA0)          # pseudo-density at z = 0
PB, PT = 1000.0e2, 100.0e2         # heated layer (Pa)
DAY = 86400.0
PS_ENV = 1010.0                    # hPa, environmental surface pressure (Fig. 1 starts at 1010)


def p_of_z(z):
    return P0 * np.clip(1.0 - z / HS, 1e-6, None) ** (1.0 / KAPPA)


def z_of_p(p):
    return HS * (1.0 - (p / P0) ** KAPPA)


def rho_of_z(z):
    return RHO0 * np.clip(1.0 - z / HS, 1e-6, None) ** ((1.0 - KAPPA) / KAPPA)


def exner(z):
    """T/theta = (p/p0)^kappa = 1 - z/HS."""
    return 1.0 - z / HS


# ------------------------------------------------------------ base sounding
# Mean tropical (hurricane-season) sounding of Jordan (1958).  The paper used
# the mean Marshall Islands profile of Yanai et al. (1973); that one is in
# data/yanai1973_marshall_islands.csv (set_sounding("yanai"), the default of
# scripts/run_experiments.py).  Jordan is kept as an alternative.
_SND_P = np.array([1000, 950, 900, 850, 800, 750, 700, 650, 600, 550, 500,
                   450, 400, 350, 300, 250, 200, 175, 150, 125, 100, 80, 60]) * 100.0
_SND_T = np.array([26.0, 23.0, 20.0, 17.1, 14.3, 11.3, 8.0, 4.6, 1.0, -2.9,
                   -6.9, -11.7, -17.3, -23.9, -32.5, -42.3, -54.0, -60.4,
                   -66.6, -72.3, -73.4, -68.0, -63.0]) + 273.15


def sounding():
    """Return (p, T, theta, z) of the reference sounding."""
    theta = _SND_T * (P0 / _SND_P) ** KAPPA
    return _SND_P, _SND_T, theta, z_of_p(_SND_P)


_p, _T, _th, _z = sounding()
_theta_interp = PchipInterpolator(_z, _th, extrapolate=True)
SOUNDING = "jordan"


_YANAI_CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "yanai1973_marshall_islands.csv")


def set_sounding(kind="jordan", n2_trop=1.15e-4, n2_strat=4.0e-4, z_trop=14.0e3, z_tab=None, theta_tab=None):
    """Switch the base state used by every model built afterwards.

    'jordan'    : Jordan (1958) mean tropical sounding
    'yanai'     : Marshall Islands mean of Yanai et al. (1973), the sounding HS86 used
                  (digitised from their Fig. 9; data/yanai1973_marshall_islands.csv)
    'yanai_pe'  : the same after one vertical 1-2-1 pass of N^2 (primitive-equation runs)
    'uniform'   : constant tropospheric N^2 below z_trop, stratospheric N^2 above
    'table'     : theta_tab (K) at pseudo-heights z_tab (m)
    """
    global _theta_interp, SOUNDING
    SOUNDING = kind
    if kind in ("yanai", "yanai_pe"):
        tab = np.loadtxt(_YANAI_CSV, delimiter=",")
        z_tab, theta_tab = tab[:, 0] * 1e3, tab[:, 1 if kind == "yanai" else 2]
        kind = "table"
    if kind == "table":
        _theta_interp = PchipInterpolator(np.asarray(z_tab, float), np.asarray(theta_tab, float), extrapolate=True)
    elif kind == "jordan":
        _theta_interp = PchipInterpolator(_z, _th, extrapolate=True)
    elif kind == "uniform":
        zz = np.linspace(0.0, 16.0e3, 161)
        n2 = np.where(zz < z_trop, n2_trop, n2_strat)
        th = _th[0] * np.exp(np.concatenate([[0.0], np.cumsum(0.5 * (n2[1:] + n2[:-1]) * np.diff(zz))]) / G)
        _theta_interp = PchipInterpolator(zz, th, extrapolate=True)
    else:
        raise ValueError(kind)


def theta_bar(z):
    return _theta_interp(z)


def n2_bar(z):
    """Pseudo-height buoyancy frequency (g/theta0) d(theta_bar)/dz."""
    return G / THETA0 * _theta_interp.derivative()(z)


# ----------------------------------------------------------------- heating
# Vertical profiles, Eq. (1.7):  Q1 = Qhat sin(pi sigma) exp(-alpha sigma)
# https://derek1403.github.io/hack-schubert-1986-balanced-vortex/heating/
VERTICAL = {
    400: dict(qhat=13.8, alpha=1.81),
    500: dict(qhat=7.87, alpha=0.554),
    600: dict(qhat=4.52, alpha=-0.554),
}
R1 = 250.0e3   # radius inside which the area-mean heating equals Q1(z)


def q1_profile(z, peak=500):
    """Q1(z) in K/s (temperature tendency), Eq. (1.7)-(1.8)."""
    v = VERTICAL[peak]
    sigma = (p_of_z(z) - PT) / (PB - PT)
    out = v["qhat"] * np.sin(np.pi * sigma) * np.exp(-v["alpha"] * sigma)
    return np.where((sigma >= 0) & (sigma <= 1), out, 0.0) / DAY


def a_gauss(r0):
    """Eq. (1.9): area-mean of a exp(-(r/r0)^2) inside R1 equals 1."""
    x2 = (R1 / r0) ** 2
    return x2 / (1.0 - np.exp(-x2))


def a_ring100():
    """Ring heating (4.1) with r0 = 100 km: area-mean inside R1 equals 1."""
    from scipy.integrate import quad
    r0 = 100.0e3
    integ = quad(lambda r: (r / r0) * np.exp(0.5 * (1 - (r / r0) ** 2)) * r, 0, R1)[0]
    return R1 ** 2 / (2 * integ)


def horizontal(r, kind, r0):
    """Horizontal factor (dimensionless), including the normalization a."""
    if kind == "gauss":
        return a_gauss(r0) * np.exp(-(r / r0) ** 2)
    if kind == "ring":
        # r0 = 150, 200 km: same domain-total heating as r0 = 100 km  =>  a ~ 1/r0^2
        a = a_ring100() * (100.0e3 / r0) ** 2
        x = r / r0
        return a * x * np.exp(0.5 * (1.0 - x ** 2))
    raise ValueError(kind)


def horizontal_integral(r, kind, r0):
    """F(r) = int_0^r horizontal(r') r' dr'  (analytic)."""
    from scipy.special import erf
    if kind == "gauss":
        return a_gauss(r0) * 0.5 * r0 ** 2 * (1.0 - np.exp(-(r / r0) ** 2))
    if kind == "ring":
        a = a_ring100() * (100.0e3 / r0) ** 2
        x = r / r0
        return a * r0 ** 2 * np.exp(0.5) * (-x * np.exp(-0.5 * x ** 2)
                                            + np.sqrt(np.pi / 2) * erf(x / np.sqrt(2)))
    raise ValueError(kind)


class Heating:
    """Q/cp (K/s) and the potential-temperature tendency Qtheta = (Q/cp)/Exner."""

    def __init__(self, peak=500, kind="gauss", r0=150.0e3):
        self.peak, self.kind, self.r0 = peak, kind, r0

    def qcp(self, r, z):
        return horizontal(r, self.kind, self.r0) * q1_profile(z, self.peak)

    def qtheta(self, r, z):
        return self.qcp(r, z) / exner(z)

    def qcp_cell(self, r_lo, r_hi, z):
        """Area mean of Q/cp over the annulus r_lo < r < r_hi (exact)."""
        F = lambda r: horizontal_integral(r, self.kind, self.r0)
        ds = 0.5 * (r_hi ** 2 - r_lo ** 2)
        mid = horizontal(0.5 * (r_lo + r_hi), self.kind, self.r0)
        h = np.where(ds > 1.0, (F(r_hi) - F(r_lo)) / np.maximum(ds, 1.0), mid)
        return h * q1_profile(z, self.peak)

    @property
    def label(self):
        if self.kind == "gauss":
            return f"{self.peak} hPa peak, centre"
        return f"{self.peak} hPa peak, ring r0={self.r0/1e3:.0f} km"


# ------------------------------------------------------ vertical normal modes
def vertical_grid(J=15, dz=1000.0):
    z = np.arange(J + 1) * dz           # psi*, theta, w* levels (integer j)
    zh = (np.arange(J) + 0.5) * dz      # r, u*, zeta, q levels (j + 1/2)
    return z, zh


def base_rhoq(J=15, dz=1000.0):
    """Discrete base-state rho*q at half levels: (g/theta0) d(theta_bar)/dZ."""
    z, zh = vertical_grid(J, dz)
    th = theta_bar(z)
    return G / THETA0 * np.diff(th) / dz


def vertical_modes(J=15, dz=1000.0, f=F0, rhat=1000.0e3):
    """Generalized eigenproblem S Z = c^2 D Z (Appendix, A7-A13).

    Built to be exactly the far-field (r = R, zeta = f) limit of the discrete
    transverse-circulation operator in balanced.py, so that the lateral
    boundary condition (A16) is consistent with the interior equations.
    Returns c (m/s), Z (columns, Z^T D Z = 1), D, and lambda_m (A15).
    Derivation: https://derek1403.github.io/hack-schubert-1986-balanced-vortex/far-field-boundary/
    """
    z, zh = vertical_grid(J, dz)
    rho_h = rho_of_z(zh)
    q_h = base_rhoq(J, dz) / rho_h                      # q at half levels
    q_j = 0.5 * (q_h[:-1] + q_h[1:])                    # q at interior j = 1..J-1
    n = J - 1
    D = np.zeros((n, n))
    for j in range(n):                                   # interior level j+1
        lo, hi = RHO0 / rho_h[j], RHO0 / rho_h[j + 1]
        D[j, j] = lo + hi
        if j + 1 < n:
            D[j, j + 1] = D[j + 1, j] = -hi
    S = np.diag(RHO0 * dz ** 2 * q_j)
    c2, Zm = eigh(S, D)
    order = np.argsort(c2)[::-1]
    c = np.sqrt(c2[order])
    Zm = Zm[:, order]
    Zm *= np.sign(Zm[np.argmax(np.abs(Zm), axis=0), np.arange(n)])  # sign convention
    mu = f / c
    lam = mu * k0(mu * rhat) / k1(mu * rhat)
    return dict(c=c, Z=Zm, D=D, S=S, mu=mu, lam=lam, z=z[1:-1])

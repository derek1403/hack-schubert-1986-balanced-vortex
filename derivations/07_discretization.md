# 7. The discrete model

**Result:** the finite-difference equations (A1)–(A6) that are actually integrated, with the
misprint in (A6) corrected, and the extra steps this repository needs that the paper does not
describe: the heating in potential-radius space, the exact kinetic energy of a cell, and the
reconstruction of $v$ for plotting.

**Uses:** [(2.6)](#eq-2-6)–[(2.12)](#eq-2-12), [(2.24)](#eq-2-24a), [(2.25)](#eq-2-25)–[(2.27)](#eq-2-27),
[(3.4)](#eq-3-3), [(A16)](#eq-a16).

**Code:** `BalancedModel.diagnose`, `build_operator`, `tendency`, `diagnostics` in
[`hs86/balanced.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/balanced.py).

## Grid (Fig. 11)

$R_i = i\,\Delta R$ ($i = 0,\dots,I$), $Z_j = j\,\Delta Z$ ($j = 0,\dots,J$); $I = 50$, $J = 15$,
$\Delta R = 20$ km, $\Delta Z = 1$ km.

| Variable | Position |
|---|---|
| $\psi^*$, $\chi^*$ | $(i, j)$ |
| $\theta$, $w^*$, $\eta$ | $(i+\tfrac12, j)$ |
| $r$ (stored as $r^2$), $u^*$, $s$ | $(i, j+\tfrac12)$ |
| $\zeta$, $q$ | $(i+\tfrac12, j+\tfrac12)$ |

The only prognostic variable is $r^2(R_i, Z_{j+1/2}, T)$ (plus $\theta$ in the outermost column, see
below). One time step: $r \to \theta, \zeta, q, s \to \psi^* \to \partial r^2/\partial T$.

## Thermal wind in $(R,Z)$ and (A1)

Cross-differentiate [(2.6)](#eq-2-6) and [(2.8)](#eq-2-8): $\partial^2\Phi/\partial R\,\partial Z$ two ways.

$$
\frac{g}{\theta_0}\frac{\partial\theta}{\partial R}
= \frac{\partial}{\partial Z}\left[\frac12 f^2R\left(\frac{R^2}{r^2}-1\right)\right]
= \frac12 f^2R^3\,\frac{\partial}{\partial Z}\!\left(r^{-2}\right)
= -f^2\,\frac{R^3}{r^3}\frac{\partial r}{\partial Z}.
$$

(eq-7a)=
$$
-f^2\,\frac{R^3}{r^3}\frac{\partial r}{\partial Z} = \frac{g}{\theta_0}\frac{\partial\theta}{\partial R}.
\tag*{[7a]}
$$

Discretize the middle form at $(i, j)$:

(eq-a1)=
$$
\theta_{i-1/2,j} = \theta_{i+1/2,j} - \frac{f^2\theta_0\,\Delta R}{2g\,\Delta Z}\,R_i^3
\left(r^{-2}_{i,j+1/2} - r^{-2}_{i,j-1/2}\right).
\tag{A1}
$$

$\theta$ is integrated *inward* from the outermost column, whose $\theta$ is predicted by
[(2.10)](#eq-2-10).

## Vorticity, potential vorticity, inertial stability (A2)–(A4)

From the second form of [(2.12)](#eq-2-12), $f/\zeta = \Delta(r^2)/\Delta(R^2)$ across a cell:

(eq-a2)=
$$
\zeta_{i+1/2,j+1/2} = f\,\frac{R_{i+1}^2 - R_i^2}{r_{i+1,j+1/2}^2 - r_{i,j+1/2}^2},
\tag{A2}
$$

(eq-a3)=
$$
(\rho q)_{i+1/2,j+1/2} = \zeta_{i+1/2,j+1/2}\left(\frac{g}{f\theta_0\Delta Z}\right)\left(\theta_{i+1/2,j+1} - \theta_{i+1/2,j}\right),
\tag{A3}
$$

(eq-a4)=
$$
(\rho s)_{i,j+1/2} = f^2\left(\frac{R_i^4}{r_{i,j+1/2}^4}\right).
\tag{A4}
$$

These are [(2.24a)](#eq-2-24a) and [(2.24b)](#eq-2-24b) at the grid points.

## The elliptic equation (A5)

(2.26)–(2.27) in flux form on the staggered grid: the radial flux $q\,\partial(R\psi^*)/R\,\partial R$
at $(i\pm\tfrac12, j)$ and the vertical flux $s\,\partial\psi^*/\partial Z$ at $(i, j\pm\tfrac12)$.
The paper writes the symmetrized form (A5) for SOR. This repository assembles the same five-point
stencil directly, eliminates the ghost column with [(A16)](#eq-a16), and solves it with a sparse LU
factorization (`build_operator`). $q$ is floored at 2 % of its resting value in the operator only
(see [page 4](04_transverse_circulation.md)).

## The $r^2$ tendency, (A6) corrected

From [(2.7)](#eq-2-7) and [(2.25)](#eq-2-25):

$$
\frac{\partial}{\partial T}\!\left(\frac{r^2}{2}\right) = Ru^* = -\frac{R}{\rho}\frac{\partial\psi^*}{\partial Z}.
$$

At $(i, j+\tfrac12)$:

(eq-a6)=
$$
\frac{\partial\,r^2_{i,j+1/2}}{\partial T} = \frac{2R_i}{\rho_{j+1/2}\,\Delta Z}\left(\psi^*_{i,j} - \psi^*_{i,j+1}\right).
\tag{A6}
$$

**The paper prints $\partial r_{i,j+1/2}/\partial T$ on the left.** The units show it must be $r^2$:
$\psi^*$ has units kg m⁻¹ s⁻¹ (from $\rho u^* = -\partial\psi^*/\partial Z$), so the right-hand side
is m · (kg m⁻¹ s⁻¹) / (kg m⁻³ · m) = m² s⁻¹. See [Errata](errata.md).

The time step is classical fourth-order Runge–Kutta (`BalancedModel.step`).

## The outermost $\theta$ column

(A1) needs one $\theta$ column to start from. The column at $R_{I-1/2}$ is predicted with
[(2.10)](#eq-2-10), $\partial\theta/\partial T = \mathcal{Q} - (\theta_0/g)\,q\,\rho w^*$, with
$\rho w^* = \partial(R\psi^*)/R\,\partial R$ from (2.25). (`tendency`, "outer theta column".)

## Heating in potential-radius space

The heating is prescribed in physical space, $\mathbf{Q}(r,z)$, but the model needs it at
$(R_{i+1/2}, Z_j)$. A cell $[R_i, R_{i+1}]$ covers the physical annulus $[r_i, r_{i+1}]$. Since
$\rho\,r\,dr = \rho\,(f/\zeta)\,R\,dR$ is the mass element, the cell value must be the **area mean over
the annulus**:

(eq-7b)=
$$
\overline{\mathbf{Q}}_{i+1/2,j} = \frac{\int_{r_i}^{r_{i+1}}\mathbf{Q}(r,Z_j)\,r\,dr}{\tfrac12\left(r_{i+1}^2 - r_i^2\right)} .
\tag*{[7b]}
$$

For the Gaussian and ring profiles the integral is analytic (`Heating.qcp_cell`,
`horizontal_integral`). Sampling $\mathbf{Q}$ at the centre of the cell instead is wrong where
$\zeta \to 0$: one $R$ cell then spans hundreds of km, and $H$ is overestimated by ~15 % late in
the run, so that $dK/dt \neq C$.

## Kinetic energy of a cell

Inside one cell $\zeta$ is constant (A2), so $M$ is linear in $r^2$:
$M = a + \tfrac12\zeta r^2$, with $a$ fixed by $M = \tfrac12 fR_i^2$ at $r = r_i$. Then
$v = M/r - fr/2 = a/r + \tfrac12(\zeta - f)\,r$, and with $\sigma = r^2$ ($r\,dr = d\sigma/2$):

(eq-7c)=
$$
\int_{r_i}^{r_{i+1}}\tfrac12 v^2\,r\,dr
= \frac14\left[a^2\ln\frac{\sigma_{i+1}}{\sigma_i} + a(\zeta - f)(\sigma_{i+1} - \sigma_i)
+ \frac{(\zeta - f)^2}{8}\left(\sigma_{i+1}^2 - \sigma_i^2\right)\right].
\tag*{[7c]}
$$

$K$ (3.4) is the sum of [7c] times $\rho_{j+1/2}\Delta Z$. This is exact for the discrete state, and
it keeps $dK/dt = C$ to within the time-stepping error.

## Reconstructing $v(r,z)$ for plotting

The model state is $r(R)$. To draw $v$ on a regular $r$ grid, interpolate the **conserved** quantity
$M = \tfrac12 fR^2$ as a function of $r$ through the cell edges (monotone PCHIP), then
$v = M/r - fr/2$ from [[2b]](#eq-2b). Interpolating $v$ itself gives saw-toothed contours, because $v$
is not smooth across the cell edges, but $M$ is monotone in $r$.

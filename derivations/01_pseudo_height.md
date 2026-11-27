# 1. Pseudo-height coordinate

**Result:** the axisymmetric $f$-plane equations (1.1)–(1.5) of the paper, written in the
pseudo-height $z$ of Hoskins & Bretherton (1972). In this coordinate the hydrostatic and continuity
equations take the same form as in a Boussinesq fluid, while remaining exact for a compressible
atmosphere.

**Uses:** nothing from this site. Starting points are the axisymmetric primitive equations in
pressure coordinates, $p\,\alpha = R_dT$, and $\theta = T(p_0/p)^\kappa$ with $\kappa = R_d/c_p$.

**Code:** [`hs86/common.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/common.py)
(`z_of_p`, `p_of_z`, `rho_of_z`, `exner`); [`hs86/pe.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/pe.py) integrates (1.1)–(1.5).

## Definitions

(eq-1a)=
$$
z \equiv \frac{c_p\theta_0}{g}\left[1-\left(\frac{p}{p_0}\right)^{\kappa}\right],
\qquad
\Pi \equiv \left(\frac{p}{p_0}\right)^{\kappa} = 1-\frac{gz}{c_p\theta_0},
\qquad
\rho(z) \equiv -\frac{1}{g}\frac{dp}{dz}.
\tag*{[1a]}
$$

$z$ is a monotonic function of $p$ only, so it is a valid vertical coordinate. Its scale
$H_s = c_p\theta_0/g \approx 30.7$ km. $\Pi$ is the Exner function, so $T = \Pi\theta$. $\rho$ is the
*pseudo-density*; it is a fixed function of $z$ and does not change with time.

## Pseudo-density as a function of $z$

From [1a], $p = p_0\Pi^{1/\kappa}$ and $d\Pi/dz = -g/(c_p\theta_0)$, so

$$
\frac{dp}{dz} = \frac{p_0}{\kappa}\Pi^{1/\kappa-1}\frac{d\Pi}{dz}
= -\frac{p_0\,g}{R_d\theta_0}\,\Pi^{(1-\kappa)/\kappa}.
$$

(eq-1b)=
$$
\rho(z) = \frac{p_0}{R_d\theta_0}\left(1-\frac{gz}{c_p\theta_0}\right)^{(1-\kappa)/\kappa}
= \rho_0\left(\frac{p}{p_0}\right)^{1-\kappa}.
\tag*{[1b]}
$$

This is what `rho_of_z` computes.

## Hydrostatic equation (1.3)

In pressure coordinates $\partial\phi/\partial p = -\alpha = -R_dT/p$. Differentiating [1a],

$$
\frac{dz}{dp} = -\frac{c_p\theta_0}{g}\,\frac{\kappa}{p}\left(\frac{p}{p_0}\right)^{\kappa}
= -\frac{R_d\theta_0}{g}\,\frac{\Pi}{p}.
$$

Hence

$$
\frac{\partial\phi}{\partial z} = \frac{\partial\phi/\partial p}{dz/dp}
= \frac{R_dT}{p}\cdot\frac{g\,p}{R_d\theta_0\,\Pi} = \frac{g}{\theta_0}\,\frac{T}{\Pi}.
$$

With $T = \Pi\theta$:

(eq-1-3)=
$$
\frac{\partial\phi}{\partial z} = \frac{g}{\theta_0}\,\theta.
\tag{1.3}
$$

Buoyancy is exactly linear in $\theta$, as in the Boussinesq approximation, but nothing has been
approximated.

## Continuity equation (1.4)

The axisymmetric continuity equation in pressure coordinates is

$$
\frac{\partial(ru)}{r\,\partial r} + \frac{\partial\omega}{\partial p} = 0,
\qquad \omega = \frac{Dp}{Dt}.
$$

Define $w \equiv Dz/Dt$. Since $z = z(p)$, $w = (dz/dp)\,\omega$, so by [1a]
$\omega = (dp/dz)\,w = -g\rho w$. Then

$$
\frac{\partial\omega}{\partial p} = \frac{1}{dp/dz}\frac{\partial(-g\rho w)}{\partial z}
= \frac{1}{-g\rho}\left(-g\,\frac{\partial(\rho w)}{\partial z}\right)
= \frac{\partial(\rho w)}{\rho\,\partial z},
$$

(eq-1-4)=
$$
\frac{\partial(ru)}{r\,\partial r} + \frac{\partial(\rho w)}{\rho\,\partial z} = 0.
\tag{1.4}
$$

## Thermodynamic equation (1.5)

The first law, $c_p\,DT/Dt - \alpha\,Dp/Dt = \mathbf{Q}$, divided by $c_pT$ is
$D\ln\theta/Dt = \mathbf{Q}/(c_pT)$. In $(r,z)$, $D/Dt = \partial_t + u\,\partial_r + w\,\partial_z$:

(eq-1-5)=
$$
\frac{\partial\ln\theta}{\partial t} + u\frac{\partial\ln\theta}{\partial r}
+ w\frac{\partial\ln\theta}{\partial z} = \frac{\mathbf{Q}}{c_pT}.
\tag{1.5}
$$

For later use we write the right-hand side of the $\theta$ equation as

(eq-1c)=
$$
\frac{D\theta}{Dt} = \mathcal{Q},
\qquad
\mathcal{Q} \equiv \frac{\theta}{c_pT}\,\mathbf{Q} = \frac{\mathbf{Q}}{c_p\Pi}.
\tag*{[1c]}
$$

$\mathbf{Q}$ is the heating rate in J kg⁻¹ s⁻¹; $\mathcal{Q}$ is the resulting $\theta$ tendency in K s⁻¹.
In the code `Heating.qcp` returns $\mathbf{Q}/c_p$ and `Heating.qtheta` returns $\mathcal{Q}$.

## Momentum equations (1.1)–(1.2)

Axisymmetric radial and tangential momentum on an $f$-plane, inviscid. The pressure-gradient force in
pressure (and hence pseudo-height) coordinates is $-\nabla_p\phi$:

(eq-1-1)=
$$
\frac{\partial u}{\partial t} + u\frac{\partial u}{\partial r} + w\frac{\partial u}{\partial z}
- \left(f + \frac{v}{r}\right)v + \frac{\partial\phi}{\partial r} = 0,
\tag{1.1}
$$

(eq-1-2)=
$$
\frac{\partial v}{\partial t} + u\frac{\partial v}{\partial r} + w\frac{\partial v}{\partial z}
+ \left(f + \frac{v}{r}\right)u = 0.
\tag{1.2}
$$

The *linear model* of the paper drops all advection terms and the curvature terms $v^2/r$, $uv/r$,
and replaces $\partial\ln\theta/\partial z$ in (1.5) by that of the fixed mean sounding.

**Next:** [2. Gradient balance](02_gradient_balance.md) replaces (1.1) by a diagnostic balance.

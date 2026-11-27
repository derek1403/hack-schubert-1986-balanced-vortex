# 3. Potential-radius coordinates

**Result:** the transformed balanced system (2.6)–(2.10), Table 1 of the paper (right column), in
$(R, Z, T)$ with $Z = z$, $T = t$.

**Uses:** [(2.1)](#eq-2-1)–[(2.5)](#eq-2-5), [[2b]](#eq-2b).

**Code:** the balanced model ([`hs86/balanced.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/balanced.py))
carries $r(R,Z,T)$ on a fixed $(R,Z)$ grid; everything else is diagnosed from it.

Upper-case symbols mark derivatives at constant potential radius ($\partial/\partial Z$,
$\partial/\partial T$); lower-case ones are at constant physical radius ($\partial/\partial z$,
$\partial/\partial t$).

## Absolute vorticity and the radial derivative (2.11)–(2.12)

The absolute vertical vorticity is
$\zeta = f + \partial(rv)/r\partial r = \partial M/r\partial r$. With $M = fR^2/2$ [[2b]](#eq-2b):

(eq-2-12)=
$$
\frac{\zeta}{f} = \frac{\partial}{r\,\partial r}\!\left(\frac{R^2}{2}\right)
\qquad\text{or}\qquad
\frac{f}{\zeta} = \frac{\partial}{R\,\partial R}\!\left(\frac{r^2}{2}\right).
\tag{2.12}
$$

The second form is the inverse of the first, since $R\,dR = (\zeta/f)\,r\,dr$ at fixed $z$.
Therefore, for any field,

(eq-2-11)=
$$
\frac{\partial}{r\,\partial r} = \frac{\zeta}{f}\,\frac{\partial}{R\,\partial R}.
\tag{2.11}
$$

The mapping $r \leftrightarrow R$ is one-to-one as long as $\zeta/f > 0$ (inertial stability). In the
outflow, where $\zeta \to 0$, one $R$ interval covers a very wide physical annulus.

## Vertical and time derivatives

At fixed $R$, $r$ changes with $Z$ and $T$. The chain rule gives, for any field $A$,

(eq-3a)=
$$
\left.\frac{\partial A}{\partial Z}\right|_R = \left.\frac{\partial A}{\partial z}\right|_r
+ \left.\frac{\partial r}{\partial Z}\right|_R \frac{\partial A}{\partial r},
\qquad
\left.\frac{\partial A}{\partial T}\right|_R = \left.\frac{\partial A}{\partial t}\right|_r
+ \left.\frac{\partial r}{\partial T}\right|_R \frac{\partial A}{\partial r}.
\tag*{[3a]}
$$

Because $R$ is conserved [(2.2)](#eq-2-2), the material derivative has no $\partial/\partial R$ term:

(eq-3b)=
$$
\frac{D}{Dt} = \frac{\partial}{\partial T} + w\,\frac{\partial}{\partial Z}.
\tag*{[3b]}
$$

*Proof.* In $(R,Z,T)$, $D/Dt = \partial_T + (DR/Dt)\,\partial_R + (DZ/Dt)\,\partial_Z$, with
$DR/Dt = 0$ and $DZ/Dt = Dz/Dt = w$.

## Radial velocity: $u^*$ and the prognostic equation (2.7)

Apply [[3b]](#eq-3b) to $r$ itself: $Dr/Dt = u$, so $\partial r/\partial T + w\,\partial r/\partial Z = u$.
Define

(eq-2-14)=
$$
Ru^* \equiv r\left(u - w\frac{\partial r}{\partial Z}\right).
\tag{2.14}
$$

Then $r\,\partial r/\partial T = Ru^*$, that is,

(eq-2-7)=
$$
\frac{\partial}{\partial T}\!\left(\frac{r^2}{2}\right) - Ru^* = 0.
\tag{2.7}
$$

This is the only prognostic equation of the balanced model: it moves the physical radius of each
$R$-surface. $u^*$ is the radial velocity *relative to the sloping $R$-surfaces*.

## Gradient balance (2.6) and hydrostatic balance (2.8)

Define the geopotential-like function

(eq-2-13)=
$$
\Phi \equiv \phi + \tfrac12 v^2 = \phi + \tfrac18 f^2\,\frac{(R^2-r^2)^2}{r^2}.
\tag{2.13}
$$

From [[2b]](#eq-2b), at fixed $R$, $v = M/r - fr/2$ with $M = fR^2/2$ depending on $R$ only. Hence

(eq-3c)=
$$
\left.\frac{\partial v}{\partial r}\right|_R = -\left(\frac{v}{r}+f\right),
\qquad
\left.\frac{\partial v}{\partial R}\right|_r = \frac{fR}{r}.
\tag*{[3c]}
$$

**Radial derivative.** Using $\partial\phi/\partial R|_Z = (\partial r/\partial R)\,\partial\phi/\partial r$
and [(2.1)](#eq-2-1) in the form $\partial\phi/\partial r = (f+v/r)v$:

$$
\frac{\partial\Phi}{\partial R} = \frac{\partial r}{\partial R}\left(f+\frac{v}{r}\right)v
+ v\left[\frac{fR}{r} - \left(\frac{v}{r}+f\right)\frac{\partial r}{\partial R}\right]
= \frac{fRv}{r}.
$$

With $v$ from [[2b]](#eq-2b):

(eq-2-6)=
$$
\frac12 f^2 R\left(\frac{R^2-r^2}{r^2}\right) = \frac{\partial\Phi}{\partial R}.
\tag{2.6}
$$

**Vertical derivative.** By [[3a]](#eq-3a) and [[3c]](#eq-3c), at fixed $R$,

$$
\frac{\partial\Phi}{\partial Z}
= \underbrace{\frac{\partial\phi}{\partial z} + \frac{\partial r}{\partial Z}\left(f+\frac{v}{r}\right)v}_{\partial\phi/\partial Z|_R}
\;-\; v\left(\frac{v}{r}+f\right)\frac{\partial r}{\partial Z}
= \frac{\partial\phi}{\partial z},
$$

and with [(2.3)](#eq-2-3):

(eq-2-8)=
$$
\frac{g}{\theta_0}\,\theta = \frac{\partial\Phi}{\partial Z}.
\tag{2.8}
$$

The $v^2/2$ in $\Phi$ was chosen exactly so that the slope terms cancel.

## Continuity (2.9)

**Mass in an $R$-column.** At fixed $Z$, $r\,dr = r\,(\partial r/\partial R)\,dR = (f/\zeta)\,R\,dR$
by [(2.12)](#eq-2-12). The mass in a ring $dR\,dZ$ is therefore $2\pi\rho\,(f/\zeta)\,R\,dR\,dZ$.

No mass crosses a surface of constant $R$ (it is material), and the vertical speed through a
surface of constant $Z$ is $w$. Mass conservation of the ring is

(eq-3d)=
$$
\frac{\partial}{\partial T}\!\left(\rho\,\frac{f}{\zeta}\right)
+ \frac{\partial}{\partial Z}\!\left(\rho\,\frac{f}{\zeta}\,w\right) = 0 .
\tag*{[3d]}
$$

Define the vertical velocity in $(R,Z)$ space

(eq-2-15)=
$$
w^* \equiv \frac{f}{\zeta}\,w .
\tag{2.15}
$$

$\rho$ does not depend on $T$, and by [(2.12)](#eq-2-12) and [(2.7)](#eq-2-7)

$$
\frac{\partial}{\partial T}\!\left(\frac{f}{\zeta}\right)
= \frac{\partial}{R\,\partial R}\,\frac{\partial}{\partial T}\!\left(\frac{r^2}{2}\right)
= \frac{\partial(Ru^*)}{R\,\partial R}.
$$

Dividing [[3d]](#eq-3d) by $\rho$:

(eq-2-9)=
$$
\frac{\partial(Ru^*)}{R\,\partial R} + \frac{\partial(\rho w^*)}{\rho\,\partial Z} = 0.
\tag{2.9}
$$

It has the same form as (2.4) with $(r,u,w) \to (R,u^*,w^*)$.

## Thermodynamics (2.10) and potential vorticity

By [[3b]](#eq-3b), [(2.5)](#eq-2-5) becomes $\partial\theta/\partial T + w\,\partial\theta/\partial Z = \mathcal{Q}$.
With $w = (\zeta/f)\,w^*$:

$$
w\,\frac{\partial\theta}{\partial Z} = \frac{\theta_0}{g}\,
\underbrace{\frac{\zeta}{f}\,\frac{g}{\theta_0}\frac{\partial\theta}{\partial Z}}_{\rho q}\,w^* .
$$

This defines the potential vorticity and, for use on page 4, the inertial stability:

(eq-2-24a)=
$$
\rho q \equiv \frac{\zeta}{f}\,\frac{g}{\theta_0}\frac{\partial\theta}{\partial Z},
\tag{2.24a}
$$

(eq-2-24b)=
$$
\rho s \equiv f^2\,\frac{R^4}{r^4}.
\tag{2.24b}
$$

(eq-2-10)=
$$
\frac{\partial\theta}{\partial T} + \frac{\theta_0}{g}\,q\,\rho w^* = \mathcal{Q}.
\tag{2.10}
$$

$q$ is Ertel's potential vorticity, including the tilting term, times the constant $g/(f\theta_0)$.
By [[3a]](#eq-3a), $\partial\theta/\partial Z|_R = \partial\theta/\partial z + (\partial r/\partial Z)_R\,\partial\theta/\partial r$,
and from $\partial M/\partial Z|_R = 0$, $(\partial r/\partial Z)_R = -(\partial v/\partial z)/\zeta$. Hence

(eq-3e)=
$$
\zeta\left.\frac{\partial\theta}{\partial Z}\right|_R
= \zeta\frac{\partial\theta}{\partial z} - \frac{\partial v}{\partial z}\frac{\partial\theta}{\partial r},
\tag*{[3e]}
$$

which is $\rho$ times the axisymmetric Ertel potential vorticity in pseudo-height. In $(R,Z)$ space it
has no cross term. $q$ multiplies $w^*$ in (2.10): **where $q$ is large, a given heating produces
little vertical motion and mostly warms the column.**

## Summary: the two systems side by side

| | $(r, z, t)$ | $(R, Z, T)$ |
|---|---|---|
| balance | [(2.1)](#eq-2-1) | [(2.6)](#eq-2-6) |
| momentum | [(2.2)](#eq-2-2) | [(2.7)](#eq-2-7) |
| hydrostatic | [(2.3)](#eq-2-3) | [(2.8)](#eq-2-8) |
| continuity | [(2.4)](#eq-2-4) | [(2.9)](#eq-2-9) |
| thermodynamic | [(2.5)](#eq-2-5) | [(2.10)](#eq-2-10) |

In $(R,Z)$ the advection terms have disappeared: the nonlinearity now sits in the coefficients $q$
and $s$, and in the map $r(R,Z,T)$.

**Next:** [4. Transverse circulation](04_transverse_circulation.md).

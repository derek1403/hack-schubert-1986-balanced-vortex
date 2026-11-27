# 4. Transverse circulation: the transformed Eliassen equation

**Result:** the diagnostic equation (2.26)–(2.27) for the streamfunction $\psi^*$ of the transverse
(secondary) circulation, and the two properties every later page relies on: $L^*$ is
**self-adjoint**, and it is **elliptic** while $q > 0$ and $s > 0$.

**Uses:** [(2.6)](#eq-2-6)–[(2.10)](#eq-2-10), [(2.24)](#eq-2-24a).

**Code:** `BalancedModel.build_operator` and `BalancedModel.solve` in
[`hs86/balanced.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/balanced.py).

## Tendency equations (2.22)–(2.23)

Differentiate the two balance relations in time and use the two prognostic equations.

**From hydrostatic balance.** $\partial/\partial T$ of [(2.8)](#eq-2-8) and [(2.10)](#eq-2-10):

$$
\Phi_{ZT} = \frac{g}{\theta_0}\frac{\partial\theta}{\partial T}
= \frac{g}{\theta_0}\left(\mathcal{Q} - \frac{\theta_0}{g}\,q\,\rho w^*\right),
$$

(eq-2-22)=
$$
\Phi_{ZT} + q\,\rho w^* = \frac{g}{\theta_0}\,\mathcal{Q}.
\tag{2.22}
$$

**From gradient balance.** $\partial/\partial T$ of [(2.6)](#eq-2-6) at fixed $R$, then [(2.7)](#eq-2-7):

$$
\Phi_{RT} = \frac12 f^2 R^3\,\frac{\partial}{\partial T}\!\left(\frac{1}{r^2}\right)
= -\,\frac{f^2R^3}{r^4}\,\frac{\partial}{\partial T}\!\left(\frac{r^2}{2}\right)
= -\,\frac{f^2R^3}{r^4}\,Ru^*,
$$

and with $\rho s = f^2R^4/r^4$ [(2.24b)](#eq-2-24b):

(eq-2-23)=
$$
\Phi_{RT} + s\,\rho u^* = 0.
\tag{2.23}
$$

## Streamfunction (2.25)

The continuity equation [(2.9)](#eq-2-9), multiplied by $\rho(Z)$, is
$\partial(R\rho u^*)/R\partial R + \partial(\rho w^*)/\partial Z = 0$. It is satisfied identically by

(eq-2-25)=
$$
\left(\rho u^*,\ \rho w^*\right) = \left(-\frac{\partial\psi^*}{\partial Z},\ \frac{\partial(R\psi^*)}{R\,\partial R}\right).
\tag{2.25}
$$

*Check:* $-\partial^2(R\psi^*)/R\,\partial R\,\partial Z + \partial^2(R\psi^*)/R\,\partial R\,\partial Z = 0$.

## Eliminating the tendency: (2.26)–(2.27)

$\Phi_{ZTR} = \Phi_{RTZ}$. Take $\partial/\partial R$ of (2.22) minus $\partial/\partial Z$ of (2.23):

$$
\frac{\partial}{\partial R}\big(q\,\rho w^*\big) - \frac{\partial}{\partial Z}\big(s\,\rho u^*\big)
= \frac{g}{\theta_0}\frac{\partial\mathcal{Q}}{\partial R}.
$$

Insert (2.25):

(eq-2-26)=
$$
L^*\psi^* = \frac{g}{\theta_0}\,\frac{\partial\mathcal{Q}}{\partial R},
\tag{2.26}
$$

(eq-2-27)=
$$
L^*(\ ) \equiv \frac{\partial}{\partial R}\left(q\,\frac{\partial R(\ )}{R\,\partial R}\right)
+ \frac{\partial}{\partial Z}\left(s\,\frac{\partial(\ )}{\partial Z}\right).
\tag{2.27}
$$

Boundary conditions: $\psi^* = 0$ at the bottom, top and $R = 0$, and $\psi^* \to 0$ as
$R \to \infty$ (handled on [page 6](06_far_field_boundary.md)).

At each instant $\psi^*$ is fixed by the heating gradient and by two coefficients that depend only
on the current vortex: $q$ (static stability, weighted by vorticity) and $s$ (inertial stability).
In physical space the same equation (Eliassen 1952) has a cross-derivative baroclinicity term, (2.21);
in $(R,Z)$ the baroclinicity is absorbed into the coordinates.

## Property 1: $L^*$ is self-adjoint

For any $a, b$ that satisfy the homogeneous boundary conditions,

(eq-4a)=
$$
\iint a\,L^*b\;R\,dR\,dZ
= -\iint\left[\frac{q}{R}\,\frac{\partial(Ra)}{\partial R}\frac{\partial(Rb)}{\partial R}
+ R\,s\,\frac{\partial a}{\partial Z}\frac{\partial b}{\partial Z}\right]dR\,dZ
= \iint b\,L^*a\;R\,dR\,dZ .
\tag*{[4a]}
$$

*Proof.* Radial term: $\int aR\,\partial_R F\,dR = -\int F\,\partial_R(aR)\,dR$ with
$F = q\,\partial_R(Rb)/R$; the boundary term vanishes because $Ra = 0$ at $R = 0$ and $a \to 0$ far
away. Vertical term: $\int a\,\partial_Z(s\,\partial_Z b)\,dZ = -\int s\,\partial_Z a\,\partial_Z b\,dZ$;
$a = 0$ at the bottom and top. The middle expression is symmetric in $a$ and $b$. ∎

This is used for (3.10) on [page 5](05_energetics.md).

## Property 2: ellipticity, and what happens as $q \to 0$

(2.27) has no cross-derivative term, so it is elliptic exactly when $q$ and $s$ have the same sign.
$s = f^2R^4/(\rho r^4) > 0$ always. So:

$$
L^* \text{ is elliptic} \iff q > 0 .
$$

Setting $a = b$ in [[4a]](#eq-4a) shows $-L^*$ is positive definite under the same condition, so the
discrete system has a unique solution.

Above the heating maximum, heating decreases with height, so $\partial\theta/\partial Z$ and hence $q$
decrease with time ([(2.10)](#eq-2-10)). In long runs $q$ approaches zero in the upper-level outflow.
The paper does not say how this was handled. This repository floors $q$ **inside the operator only**
at 2 % of its resting value (`q_floor` in `BalancedModel`); the state is not modified. Results do not
depend on the floor between 0.5 % and 10 % (see the README, pitfall 5).

## For comparison: physical space (2.16)–(2.21)

The same elimination applied to (2.1)–(2.5), with $(\rho u, \rho w) = (-\partial\psi/\partial z,\ \partial(r\psi)/r\partial r)$
(2.19), gives (2.20)–(2.21):

$$
\frac{\partial}{\partial r}\left(A\,\frac{\partial(r\psi)}{r\,\partial r} + B\,\frac{\partial\psi}{\partial z}\right)
+ \frac{\partial}{\partial z}\left(B\,\frac{\partial(r\psi)}{r\,\partial r} + C\,\frac{\partial\psi}{\partial z}\right)
= \frac{g}{\theta_0}\frac{\partial\mathcal{Q}}{\partial r},
$$

with static stability $\rho A = (g/\theta_0)\,\partial\theta/\partial z$, baroclinicity
$\rho B = -(g/\theta_0)\,\partial\theta/\partial r = -f^2(R^3/r^3)\,\partial R/\partial z$, and inertial
stability $\rho C = f^2(R^3/r^3)\,\partial R/\partial r$ (2.18). It is elliptic when $AC - B^2 > 0$,
which is $q > 0$ again. The model does not use this form.

**Next:** [5. Energetics and dynamic efficiency](05_energetics.md).

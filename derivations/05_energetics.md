# 5. Energetics and dynamic efficiency

**Result:** the energy cycle $dP/dt = H - C$, $dK/dt = C$, and the expression of the conversion $C$
as a heating-weighted integral of the dynamic efficiency $\eta(r,z)$, which depends only on the
instantaneous vortex:

$$
C = \iint \eta\,\mathbf{Q}\,\rho\,r\,dr\,dz, \qquad \bar\eta = \frac{C}{H}.
$$

**Uses:** [[1a]](#eq-1a), [[1c]](#eq-1c), [(1.2)](#eq-1-2)–[(1.4)](#eq-1-4), [(2.1)](#eq-2-1),
[(2.11)](#eq-2-11), [(2.15)](#eq-2-15), [(2.25)](#eq-2-25), [(2.26)](#eq-2-26), [[4a]](#eq-4a).

**Code:** `BalancedModel.diagnostics` in
[`hs86/balanced.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/balanced.py)
computes $\chi^*$, $\eta^*$, $\eta$, $H$, $C$ (both from (3.14) and from (3.8), as a check), $K$ and $\bar\eta$.

## Energy integrals (3.3)–(3.6)

Over the domain $0 \le r < \infty$, $0 \le z \le z_T$ (factors of $2\pi$ omitted):

(eq-3-3)=
$$
\begin{aligned}
P &= \iint c_p T\,\rho\,r\,dr\,dz, &\qquad K &= \iint \tfrac12 v^2\,\rho\,r\,dr\,dz,\\
H &= \iint \mathbf{Q}\,\rho\,r\,dr\,dz, &\qquad C &= \iint \frac{g}{\theta_0}\,w\,\theta\,\rho\,r\,dr\,dz .
\end{aligned}
\tag{3.3–3.6}
$$

$P$ is total potential energy (internal plus potential; for a hydrostatic atmosphere both are
proportional to $c_pT$), $K$ the kinetic energy of the balanced (tangential) flow, $H$ the heating,
$C$ the conversion.

Throughout, $\rho\,r\,dr\,dz$ is a mass element, and for any $A$,
$\frac{d}{dt}\iint A\,\rho\,r\,dr\,dz = \iint \frac{DA}{Dt}\,\rho\,r\,dr\,dz$ by continuity (1.4),
given $w = 0$ at the bottom and top and no flux at large $r$.

## $dK/dt = C$ (3.2)

Using (1.2), $Dv/Dt = -(f + v/r)u$, then gradient balance (2.1):

$$
\frac{dK}{dt} = \iint v\frac{Dv}{Dt}\,\rho r\,dr\,dz
= -\iint \left(f+\frac{v}{r}\right)v\,u\,\rho r\,dr\,dz
= -\iint \frac{\partial\phi}{\partial r}\,\rho r u\,dr\,dz .
$$

Integrate by parts in $r$, use continuity (1.4), then by parts in $z$, then hydrostatic (1.3):

$$
= \iint \phi\,\frac{\partial(\rho r u)}{\partial r}\,dr\,dz
= -\iint \phi\,\frac{\partial(\rho w)}{\partial z}\,r\,dr\,dz
= \iint \frac{\partial\phi}{\partial z}\,\rho w\,r\,dr\,dz
= \iint \frac{g}{\theta_0}\theta\,w\,\rho\,r\,dr\,dz,
$$

(eq-3-2)=
$$
\frac{dK}{dt} = C .
\tag{3.2}
$$

## $dP/dt = H - C$ (3.1)

$T = \Pi\theta$ with $\Pi(z) = 1 - gz/(c_p\theta_0)$ [[1a]](#eq-1a), so
$D(c_pT)/Dt = c_p\Pi\,D\theta/Dt + c_p\theta\,w\,d\Pi/dz$. With [[1c]](#eq-1c), $c_p\Pi\,\mathcal{Q} = \mathbf{Q}$,
and $c_p\,d\Pi/dz = -g/\theta_0$:

$$
\frac{dP}{dt} = \iint\left(\mathbf{Q} - \frac{g}{\theta_0}\,\theta w\right)\rho\,r\,dr\,dz,
$$

(eq-3-1)=
$$
\frac{dP}{dt} = H - C .
\tag{3.1}
$$

Heating creates $P$; the circulation converts it to $K$ at rate $C$. The question of the paper is
what fraction $C/H$ of the heating becomes kinetic energy.

## $C$ in $(R,Z)$ space (3.7)–(3.8)

By (2.11)/(2.12), $r\,dr = (f/\zeta)\,R\,dR$, and by (2.15), $w = (\zeta/f)\,w^*$. The two factors cancel:

(eq-3-7)=
$$
C = \iint \frac{g}{\theta_0}\,w^*\theta\,\rho\,R\,dR\,dZ .
\tag{3.7}
$$

Insert $\rho w^* = \partial(R\psi^*)/R\partial R$ (2.25) and integrate by parts in $R$
($R\psi^* = 0$ at $R = 0$ and far away):

(eq-3-8)=
$$
C = -\iint \psi^*\,\frac{g}{\theta_0}\frac{\partial\theta}{\partial R}\,R\,dR\,dZ .
\tag{3.8}
$$

$C$ is positive when the transverse circulation carries warm air up and cold air down.

## The displacement streamfunction $\chi^*$ (3.9)–(3.10)

Define $\chi^*$ by the same operator as $\psi^*$ but with the *temperature* gradient as forcing:

(eq-3-9)=
$$
L^*\chi^* = \frac{g}{\theta_0}\frac{\partial\theta}{\partial R},
\tag{3.9}
$$

with the boundary conditions of (2.26). $\chi^*$ depends only on the current vortex ($\theta$, $q$, $s$),
not on the heating. Then, using self-adjointness [[4a]](#eq-4a) and (2.26),

(eq-3-10)=
$$
C = -\iint \psi^*\,L^*\chi^*\,R\,dR\,dZ = -\iint \chi^*\,L^*\psi^*\,R\,dR\,dZ
= -\iint \chi^*\,\frac{g}{\theta_0}\frac{\partial\mathcal{Q}}{\partial R}\,R\,dR\,dZ .
\tag{3.10}
$$

## Dynamic efficiency (3.11)–(3.14)

Integrate (3.10) by parts in $R$ once more:

$$
C = \iint \frac{g}{\theta_0}\,\mathcal{Q}\,\frac{\partial(R\chi^*)}{\partial R}\,dR\,dZ .
$$

Convert $\mathcal{Q}$ to the heating rate $\mathbf{Q}$. By [[1c]](#eq-1c) and [[1a]](#eq-1a),
$c_p\Pi = (g/\theta_0)\,(c_p\theta_0/g - Z)$, so

$$
\frac{g}{\theta_0}\,\mathcal{Q} = \frac{g}{\theta_0}\,\frac{\mathbf{Q}}{c_p\Pi}
= \left(\frac{c_p\theta_0}{g} - Z\right)^{-1}\mathbf{Q} .
$$

Therefore

(eq-3-11)=
$$
C = \iint \eta^*\,\mathbf{Q}\,\rho\,R\,dR\,dZ,
\tag{3.11}
$$

(eq-3-12)=
$$
\rho\,\eta^* \equiv \left(\frac{c_p\theta_0}{g} - Z\right)^{-1}\frac{\partial(R\chi^*)}{R\,\partial R}.
\tag{3.12}
$$

Back to physical space with $R\,dR = (\zeta/f)\,r\,dr$:

(eq-3-13)=
$$
\eta \equiv \frac{\zeta}{f}\,\eta^*,
\tag{3.13}
$$

(eq-3-14)=
$$
C = \iint \eta\,\mathbf{Q}\,\rho\,r\,dr\,dz .
\tag{3.14}
$$

## System efficiency (3.15)

(eq-3-15)=
$$
\bar\eta \equiv \frac{C}{H} = \frac{\iint \eta\,\mathbf{Q}\,\rho\,r\,dr\,dz}{\iint \mathbf{Q}\,\rho\,r\,dr\,dz}.
\tag{3.15}
$$

$\bar\eta$ is the heating-weighted average of $\eta$.

## What this means

- $\eta(r,z,t)$ is the fraction of heat released at $(r,z)$ that is converted to kinetic energy at
  that instant. It depends only on the vortex structure, through $\chi^*$, $\zeta$ and $Z$; the
  heating enters only as the weight in (3.15).
- At rest $\theta$ is independent of $R$, so $\chi^* = 0$ and $\eta = 0$. $K$ therefore starts
  growing quadratically in time, not linearly.
- As the vortex strengthens, $\partial\theta/\partial R$, $q$ and $s$ grow, $\chi^*$ grows, and the
  same heating becomes more efficient: the nonlinear spin-up of the paper.
- Because $\eta$ enters only through the heating-weighted mean, $\bar\eta$ and $K$ can be robust while
  $\eta$ itself is sensitive where little heat is released (the upper outflow; README pitfall 7).

**Next:** [6. Far-field boundary condition](06_far_field_boundary.md).

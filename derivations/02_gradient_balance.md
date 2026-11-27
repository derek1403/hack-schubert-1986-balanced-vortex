# 2. Gradient balance and potential radius

**Result:** the balanced system (2.1)–(2.5) in $(r,z,t)$, and the definition of the potential
radius $R$.

**Uses:** [(1.1)](#eq-1-1), [(1.2)](#eq-1-2), [(1.3)](#eq-1-3), [(1.4)](#eq-1-4), [[1c]](#eq-1c).

## Absolute angular momentum is conserved

Define the absolute angular momentum per unit mass

(eq-2a)=
$$
M \equiv rv + \tfrac12 fr^2 .
\tag*{[2a]}
$$

Its material derivative, using $Dr/Dt = u$, is

$$
\frac{DM}{Dt} = r\frac{Dv}{Dt} + uv + fru
= r\left[\frac{Dv}{Dt} + \left(f+\frac{v}{r}\right)u\right] = 0
$$

by [(1.2)](#eq-1-2). (No friction, axisymmetry: no torque.)

## Potential radius

Define $R$ through

(eq-2b)=
$$
\tfrac12 fR^2 \equiv M = rv + \tfrac12 fr^2
\quad\Longleftrightarrow\quad
v = \frac{f\,(R^2-r^2)}{2r}.
\tag*{[2b]}
$$

$R$ is the radius to which a parcel would have to be moved, conserving $M$, for its tangential wind
to become zero. At rest $R = r$. Because $M$ is conserved, so is $R$:

(eq-2-2)=
$$
\frac{\partial}{\partial t}\!\left(\frac{R^2}{2}\right)
+ u\frac{\partial}{\partial r}\!\left(\frac{R^2}{2}\right)
+ w\frac{\partial}{\partial z}\!\left(\frac{R^2}{2}\right) = 0 .
\tag{2.2}
$$

(2.2) is the tangential momentum equation (1.2) rewritten. It also means that **$R$ is a material
(Lagrangian) coordinate in the radial direction**, which is what makes page 3 work.

## Gradient-wind balance (2.1)

For flows that change slowly compared with $1/f$, the radial momentum equation (1.1) is replaced by
gradient balance, which drops $Du/Dt$:

$$
\left(f+\frac{v}{r}\right)v = \frac{\partial\phi}{\partial r}.
$$

Substitute $v$ from [2b]. First $f + v/r = f + f(R^2-r^2)/(2r^2) = f(R^2+r^2)/(2r^2)$, so

$$
\left(f+\frac{v}{r}\right)v = \frac{f(R^2+r^2)}{2r^2}\cdot\frac{f(R^2-r^2)}{2r}
$$

(eq-2-1)=
$$
\frac14 f^2\,\frac{R^4-r^4}{r^3} = \frac{\partial\phi}{\partial r}.
\tag{2.1}
$$

## The remaining equations

Hydrostatic balance and continuity are unchanged:

(eq-2-3)=
$$
\frac{g}{\theta_0}\,\theta = \frac{\partial\phi}{\partial z},
\tag{2.3}
$$

(eq-2-4)=
$$
\frac{\partial(ru)}{r\,\partial r} + \frac{\partial(\rho w)}{\rho\,\partial z} = 0,
\tag{2.4}
$$

and the thermodynamic equation is [[1c]](#eq-1c) written out:

(eq-2-5)=
$$
\frac{\partial\theta}{\partial t} + u\frac{\partial\theta}{\partial r}
+ w\frac{\partial\theta}{\partial z} = \frac{\theta}{c_pT}\mathbf{Q} = \mathcal{Q}.
\tag{2.5}
$$

## What is new

(2.1)–(2.5) are five equations for $u, R, w, \theta, \phi$. Gradient balance has removed the
inertia–gravity waves. Combining (2.1) with (2.3) gives thermal-wind balance, which ties the
tangential wind to the temperature field at every instant.

The system is still awkward to integrate: the material coordinate $R$ is advected by $u$ and $w$.
The next page makes $R$ an independent variable.

**Next:** [3. Potential-radius coordinates](03_potential_radius_coordinates.md).

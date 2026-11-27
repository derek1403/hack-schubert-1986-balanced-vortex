# The Balanced Vortex, Step by Step

**Deriving Hack & Schubert (1986), from the axisymmetric primitive equations to the transformed
Eliassen equation and the dynamic efficiency.**

> Hack, J. J., and W. H. Schubert, 1986: Nonlinear response of atmospheric vortices to heating by
> organized cumulus convection. *J. Atmos. Sci.*, **43**, 1559–1573.

The paper states its equations with almost no intermediate steps; several are only quoted from
Schubert & Hack (1983). This site fills in every step. Each page starts from equations proved on
earlier pages and links back to them, so you can follow any result down to its foundations.

The code in this repository ([`hs86/`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/tree/main/hs86))
links to the equation it implements, and every equation here names the function that uses it.

## How the pieces depend on each other

```text
 1  Pseudo-height coordinate ........ hydrostatic (1.3), continuity (1.4), thermodynamics (1.5)
          │
 2  Gradient balance ................ potential radius R, angular momentum (2.1)–(2.5)
          │
 3  (r,z,t) → (R,Z,T) ............... derivative rules (2.11)–(2.12); transformed system (2.6)–(2.10)
          │
 4  Transverse circulation .......... Eliassen equation L*ψ* = (g/θ0) ∂Q/∂R  (2.22)–(2.27)
          │                            self-adjointness, ellipticity (q > 0, s > 0)
          ├──────────────────────┐
 5  Energetics & efficiency      6  Far-field boundary ... vertical modes (A7)–(A13),
    dP/dt = H − C, dK/dt = C        Bessel solution (A14), boundary condition (A15)–(A16)
    η(r,z), η̄ = C/H  (3.1)–(3.15)    │
          └──────────────────────┤
 7  Discrete model .............. thermal wind (A1), ζ, q, s (A2)–(A4), r² tendency (A6)
```

## Pages

| Page | Main result | Paper equations |
|---|---|---|
| [1. Pseudo-height coordinate](01_pseudo_height.md) | The axisymmetric equations in pseudo-height | (1.1)–(1.5) |
| [2. Gradient balance and potential radius](02_gradient_balance.md) | Balanced system in $(r,z)$ | (2.1)–(2.5) |
| [3. Potential-radius coordinates](03_potential_radius_coordinates.md) | Balanced system in $(R,Z)$ | (2.6)–(2.15), (2.24) |
| [4. Transverse circulation](04_transverse_circulation.md) | Transformed Eliassen equation | (2.16)–(2.27) |
| [5. Energetics and dynamic efficiency](05_energetics.md) | $dK/dt = C = \bar\eta H$ | (3.1)–(3.15) |
| [6. Far-field boundary condition](06_far_field_boundary.md) | Vertical modes and the decaying Bessel solution | (A7)–(A16) |
| [7. Discrete model](07_discretization.md) | The finite-difference equations that are integrated | (A1)–(A6) |
| [Heating profile](heating.md) | Normalization of the prescribed heating | (1.6)–(1.9) |
| [Errata](errata.md) | Two misprints in the appendix | (A6), (A16) |
| [Equation index](equation_index.md) | Every equation, where it is proved, where it is used | all |

## Notation

| Symbol | Meaning |
|---|---|
| $r, z, t$ | physical radius, pseudo-height, time |
| $R, Z, T$ | potential radius, pseudo-height, time; derivatives at constant $R$ |
| $u, v, w$ | radial, tangential, vertical velocity |
| $\theta$, $\theta_0$ | potential temperature, constant reference value (300 K) |
| $\phi$, $\Phi$ | geopotential, $\Phi = \phi + v^2/2$ |
| $\rho(z)$ | pseudo-density, a fixed function of $z$ |
| $\Pi$ | Exner function $(p/p_0)^\kappa = T/\theta$ |
| $\mathbf{Q}$ | diabatic heating rate (J kg⁻¹ s⁻¹) |
| $\mathcal{Q}$ | potential-temperature tendency $\theta\mathbf{Q}/(c_pT) = \mathbf{Q}/(c_p\Pi)$ (K s⁻¹) |
| $M$ | absolute angular momentum per unit mass, $rv + fr^2/2 = fR^2/2$ |
| $\zeta$ | absolute vertical vorticity |
| $q$, $s$ | potential vorticity and inertial stability, $\rho q = (\zeta/f)(g/\theta_0)\,\partial\theta/\partial Z$, $\rho s = f^2R^4/r^4$ |
| $u^*, w^*$, $\psi^*$ | transverse circulation in $(R,Z)$ and its streamfunction |
| $\chi^*$ | transverse *displacement* streamfunction, (3.9) |
| $\eta$, $\bar\eta$ | dynamic efficiency, system efficiency |

Equation numbers in parentheses, such as (2.7), are the paper's. Intermediate steps added on this
site are numbered in square brackets by page: [3a], [3b], … on page 3.

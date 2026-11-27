# Equation index

Every equation of the paper, where it is derived on this site, and where the code uses it.
"—" means the equation is part of the theory but has no direct counterpart in the code.

| Eq. | What | Derived on | Built from | Code |
|---|---|---|---|---|
| [1a]–[1b] | pseudo-height, Exner, pseudo-density | [p. 1](#eq-1a) | — | `common.z_of_p`, `p_of_z`, `rho_of_z`, `exner` |
| (1.1)–(1.2) | radial, tangential momentum | [p. 1](#eq-1-1) | — | `pe.PEModel.tendency` |
| (1.3) | hydrostatic, $\partial\phi/\partial z = g\theta/\theta_0$ | [p. 1](#eq-1-3) | [1a] | `pe.PEModel.tendency` |
| (1.4) | continuity | [p. 1](#eq-1-4) | [1a] | `pe.PEModel.tendency` |
| (1.5), [1c] | thermodynamic; $\mathcal{Q} = \mathbf{Q}/(c_p\Pi)$ | [p. 1](#eq-1-5) | [1a] | `common.Heating.qtheta` |
| (1.6)–(1.9) | heating shape and normalization | [Heating](#eq-1-6) | — | `common.q1_profile`, `a_gauss` |
| (4.1) | ring heating | [Heating](#eq-4-1) | (1.9) | `common.horizontal`, `a_ring100` |
| [2a]–[2b] | angular momentum, potential radius | [p. 2](#eq-2b) | (1.2) | `balanced.diagnostics` ($v$) |
| (2.1) | gradient wind in $R$ | [p. 2](#eq-2-1) | [2b] | — |
| (2.2) | $R$ is conserved | [p. 2](#eq-2-2) | (1.2), [2a] | — |
| (2.3)–(2.5) | hydrostatic, continuity, thermodynamic | [p. 2](#eq-2-3) | (1.3)–(1.5) | — |
| (2.11)–(2.12) | $\partial/r\partial r = (\zeta/f)\,\partial/R\partial R$; $\zeta$ | [p. 3](#eq-2-12) | [2b] | `balanced.diagnose` (A2) |
| [3a]–[3b] | derivatives at fixed $R$; $D/Dt = \partial_T + w\partial_Z$ | [p. 3](#eq-3a) | (2.2) | — |
| (2.13) | $\Phi = \phi + v^2/2$ | [p. 3](#eq-2-13) | — | — |
| (2.14), (2.7) | $u^*$; $\partial(r^2/2)/\partial T = Ru^*$ | [p. 3](#eq-2-7) | [3b] | `balanced.tendency` |
| (2.6) | gradient balance in $(R,Z)$ | [p. 3](#eq-2-6) | (2.1), [3c] | — |
| (2.8) | hydrostatic in $(R,Z)$ | [p. 3](#eq-2-8) | (2.3), [3a], [3c] | — |
| (2.15), (2.9) | $w^*$; continuity in $(R,Z)$ | [p. 3](#eq-2-9) | (2.7), (2.12), [3d] | — |
| (2.24a), [3e] | potential vorticity $q$ (Ertel) | [p. 3](#eq-2-24a) | (2.12), [3a] | `balanced.diagnose` (A3) |
| (2.24b) | inertial stability $s$ | [p. 3](#eq-2-24b) | — | `balanced.diagnose` (A4) |
| (2.10) | thermodynamic in $(R,Z)$ | [p. 3](#eq-2-10) | (2.5), [3b], (2.15) | `balanced.tendency` (outer column) |
| (2.22)–(2.23) | tendency equations | [p. 4](#eq-2-22) | (2.6)–(2.10) | — |
| (2.25) | streamfunction $\psi^*$ | [p. 4](#eq-2-25) | (2.9) | `balanced.tendency` |
| (2.26)–(2.27) | transformed Eliassen equation | [p. 4](#eq-2-26) | (2.22), (2.23), (2.25) | `balanced.build_operator`, `solve` |
| [4a] | $L^*$ self-adjoint | [p. 4](#eq-4a) | (2.27) | — |
| (2.16)–(2.21) | Eliassen equation in $(r,z)$ | [p. 4](04_transverse_circulation.md) | (2.1)–(2.5) | — |
| (3.1)–(3.2) | $dP/dt = H - C$, $dK/dt = C$ | [p. 5](#eq-3-1) | (1.2)–(1.4), (2.1), [1c] | — |
| (3.3)–(3.6) | $P$, $K$, $H$, $C$ | [p. 5](#eq-3-3) | — | `balanced.diagnostics` |
| (3.7)–(3.8) | $C$ in $(R,Z)$; via $\psi^*$ | [p. 5](#eq-3-8) | (2.11), (2.15), (2.25) | `balanced.diagnostics` (`C38`) |
| (3.9)–(3.10) | displacement streamfunction $\chi^*$ | [p. 5](#eq-3-9) | (2.26), [4a] | `balanced.diagnostics` |
| (3.11)–(3.14) | $\eta^*$, $\eta$, $C = \iint\eta\mathbf{Q}\rho r\,dr\,dz$ | [p. 5](#eq-3-12) | (3.10), [1a], [1c] | `balanced.diagnostics` |
| (3.15) | $\bar\eta = C/H$ | [p. 5](#eq-3-15) | (3.14) | `balanced.diagnostics` |
| (A1), [7a] | thermal wind in $(R,Z)$ | [p. 7](#eq-a1) | (2.6), (2.8) | `balanced.diagnose` |
| (A2)–(A4) | $\zeta$, $q$, $s$ on the grid | [p. 7](#eq-a2) | (2.12), (2.24) | `balanced.diagnose` |
| (A5) | discrete elliptic operator | [p. 7](07_discretization.md) | (2.26)–(2.27) | `balanced.build_operator` |
| (A6) **erratum** | $\partial r^2/\partial T$ | [p. 7](#eq-a6) | (2.7), (2.25) | `balanced.tendency` |
| [7b] | heating as annulus mean | [p. 7](#eq-7b) | (2.12) | `common.Heating.qcp_cell` |
| [7c] | exact kinetic energy of a cell | [p. 7](#eq-7c) | [2b], (A2) | `balanced.diagnostics` |
| (A7) | far-field equation | [p. 6](#eq-a7) | (2.26) | — |
| (A8)–(A9) | discrete in $Z$; $\mathbf S$, $\mathbf D$ | [p. 6](#eq-a8) | (A7) | `common.vertical_modes` |
| (A10)–(A13) | vertical normal modes | [p. 6](#eq-a10) | (A9) | `common.vertical_modes` |
| (A14) | modified Bessel equation | [p. 6](#eq-a14) | (A9)–(A13) | — |
| (A15), [6a] | decaying-solution condition, $\lambda_m$ | [p. 6](#eq-a15) | (A14) | `common.vertical_modes` (`lam`) |
| (A16) **erratum** | boundary column | [p. 6](#eq-a16) | (A12)–(A15) | `balanced.BalancedModel.__init__` (`Bmat`) |

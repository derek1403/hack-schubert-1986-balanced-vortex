# Errata in the appendix

Two equations in the appendix of Hack & Schubert (1986) are misprinted. Implementing them as
printed gives a model that is dimensionally wrong (A6) or a lateral boundary that amplifies instead
of absorbing (A16).

## (A6): the left-hand side is $\partial(r^2)/\partial T$

**Printed:**

$$
\frac{\partial r_{i,j+1/2}}{\partial T} = \frac{2R_i}{\rho_{j+1/2}\,\Delta Z}\left(\psi^*_{i,j} - \psi^*_{i,j+1}\right).
$$

**Correct:**

$$
\frac{\partial\,r^2_{i,j+1/2}}{\partial T} = \frac{2R_i}{\rho_{j+1/2}\,\Delta Z}\left(\psi^*_{i,j} - \psi^*_{i,j+1}\right).
$$

**Derivation.** [(2.7)](#eq-2-7) $\partial(r^2/2)/\partial T = Ru^*$ and [(2.25)](#eq-2-25)
$\rho u^* = -\partial\psi^*/\partial Z$ give $\partial r^2/\partial T = -(2R/\rho)\,\partial\psi^*/\partial Z$,
whose centred difference is the right-hand side above. Full derivation on [page 7](#eq-a6).

**Unit check.** $\psi^*$: kg m⁻¹ s⁻¹. Right-hand side: m × kg m⁻¹ s⁻¹ / (kg m⁻³ × m) = m² s⁻¹,
the units of $\partial r^2/\partial T$, not of $\partial r/\partial T$ (m s⁻¹).

## (A16): the sign before $\Delta R$ is minus

**Printed:**

$$
\boldsymbol\psi^*_{I+1} = \frac{R_I}{R_{I+1}}\left\{\boldsymbol\psi^*_I + \Delta R\sum_m \lambda_m\mathbf Z_m\mathbf Z_m^T\mathbf D\boldsymbol\psi^*_I\right\}.
$$

**Correct:**

$$
\boldsymbol\psi^*_{I+1} = \frac{R_I}{R_{I+1}}\left\{\boldsymbol\psi^*_I - \Delta R\sum_m \lambda_m\mathbf Z_m\mathbf Z_m^T\mathbf D\boldsymbol\psi^*_I\right\}.
$$

**Derivation.** (A15) $d(R\hat\psi_m)/R\,dR = -\lambda_m\hat\psi_m$ is the property of the decaying
solution $K_1(\mu_mR)$, by the Bessel identity [[6a]](#eq-6a). Its one-sided difference is
$\hat\psi_{m,I+1} = (R_I/R_{I+1})(1 - \Delta R\,\lambda_m)\,\hat\psi_{m,I}$. Full derivation on
[page 6](#eq-a16).

**Numerical check.** For one mode, the exact column-to-column ratio is
$K_1(\mu_mR_{I+1})/K_1(\mu_mR_I)$. At $\hat R = 1000$ km this is 0.918–0.956 for modes 2–5. The
corrected (A16) reproduces it to 0.2 %. The printed "+" gives 1.005–1.045: the mode grows outward,
which is the $I_1$ solution the condition was meant to remove.

## Also worth knowing

These are not misprints, but the paper does not document them (README, pitfalls 5–8):

- how the transverse-circulation equation was kept elliptic when $q \to 0$ in the outflow
  ([page 4](04_transverse_circulation.md));
- the sounding above 125 mb;
- how the heating was mapped to potential-radius space ([[7b]](#eq-7b)).

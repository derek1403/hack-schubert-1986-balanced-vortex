# 6. Far-field boundary condition and vertical modes

**Result:** a lateral boundary condition at a finite $R = \hat R$ that is equivalent to
$\psi^* \to 0$ as $R \to \infty$. Expand $\psi^*$ in vertical normal modes; each mode obeys a
modified Bessel equation; keep only the decaying solution $K_1$. Discretized, this gives (A16), which
is misprinted in the paper (see [Errata](errata.md)).

**Uses:** [(2.24)](#eq-2-24a), [(2.26)](#eq-2-26)–[(2.27)](#eq-2-27).

**Code:** `vertical_modes` in
[`hs86/common.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/common.py)
($\mathbf S$, $\mathbf D$, $c_m$, $\mathbf Z_m$, $\mu_m$, $\lambda_m$);
`BalancedModel.__init__` builds the boundary matrix `Bmat` of (A16).

## The far-field equation (A7)

Far from the vortex $\mathcal{Q} \approx 0$, $r \approx R$, $\zeta \approx f$, so by
[(2.24)](#eq-2-24a) $\rho q \approx (g/\theta_0)\,d\bar\theta/dZ = N^2(Z)$ and $\rho s \approx f^2$.
(2.26) becomes, after dividing by $f^2$,

(eq-a7)=
$$
\frac{N^2}{\rho f^2}\,\frac{\partial}{\partial R}\left(\frac{\partial(R\psi^*)}{R\,\partial R}\right)
+ \frac{\partial}{\partial Z}\left(\frac{\partial\psi^*}{\rho\,\partial Z}\right) = 0 .
\tag{A7}
$$

## Discretize in $Z$ only (A8)–(A9)

Put $\psi^*_j$ at $Z_j = j\Delta Z$, $j = 1,\dots,J$, with $\psi^*_0 = \psi^*_{J+1} = 0$ in the paper's
indexing ($\psi^*$ vanishes at the bottom and top). Centred differences, multiplied by
$\rho_0(\Delta Z)^2$:

(eq-a8)=
$$
\begin{aligned}
&\frac{\rho_0}{\rho_j}\frac{(N_j\Delta Z)^2}{f^2}\,\frac{\partial}{\partial R}\left(\frac{\partial(R\psi_j^*)}{R\,\partial R}\right)
- \left\{-\frac{\rho_0}{\rho_{j-1/2}}\psi^*_{j-1}\right. \\
&\qquad\left.+ \left(\frac{\rho_0}{\rho_{j-1/2}}+\frac{\rho_0}{\rho_{j+1/2}}\right)\psi^*_j
- \frac{\rho_0}{\rho_{j+1/2}}\psi^*_{j+1}\right\} = 0 .
\end{aligned}
\tag{A8}
$$

With $\boldsymbol\psi^* = [\psi^*_1,\dots,\psi^*_J]^T$, the diagonal static-stability matrix
$\mathbf S = \rho_0(\Delta Z)^2\,\mathrm{diag}[N_1^2/\rho_1,\dots,N_J^2/\rho_J]$ and the symmetric
tridiagonal "density" matrix $\mathbf D$ (the braces above):

(eq-a9)=
$$
\frac{1}{f^2}\,\frac{\partial}{\partial R}\left(\frac{\partial(R\,\mathbf S\boldsymbol\psi^*)}{R\,\partial R}\right) - \mathbf D\boldsymbol\psi^* = 0 .
\tag{A9}
$$

## Vertical normal modes (A10)–(A13)

(eq-a10)=
$$
\mathbf S\,\mathbf Z = c^2\,\mathbf D\,\mathbf Z .
\tag{A10}
$$

$\mathbf S$ and $\mathbf D$ are real, symmetric and positive definite ($N^2 > 0$), so the eigenvalues
$c_m^2$ are real and positive and the eigenvectors can be normalized so that

(eq-a11)=
$$
\mathbf Z_m^T\,\mathbf D\,\mathbf Z_n = \delta_{mn}.
\tag{A11}
$$

$c_m$ is the gravity-wave speed of mode $m$. The transform pair is

(eq-a12)=
$$
\boldsymbol\psi^* = \sum_{m=1}^{J}\hat\psi^*_m\,\mathbf Z_m,
\qquad
\hat\psi^*_m = \mathbf Z_m^T\,\mathbf D\,\boldsymbol\psi^* .
\tag{A12–A13}
$$

*Proof of the inverse.* Apply $\mathbf Z_n^T\mathbf D$ to the first relation and use (A11). ∎

## Each mode is a modified Bessel equation (A14)

Substitute (A12) into (A9) and apply $\mathbf Z_m^T$ on the left. By (A10),
$\mathbf Z_m^T\mathbf S\,\mathbf Z_n = c_n^2\,\mathbf Z_m^T\mathbf D\,\mathbf Z_n = c_m^2\delta_{mn}$, so the
modes decouple:

$$
\frac{c_m^2}{f^2}\,\frac{d}{dR}\left(\frac{d(R\hat\psi^*_m)}{R\,dR}\right) - \hat\psi^*_m = 0 .
$$

Define the Rossby radius $\mu_m^{-1} = c_m/f$. Expanding
$\frac{d}{dR}\frac{d(R\hat\psi)}{R\,dR} = \hat\psi'' + \hat\psi'/R - \hat\psi/R^2$ and multiplying by $R^2$:

(eq-a14)=
$$
R^2\frac{d^2\hat\psi^*_m}{dR^2} + R\frac{d\hat\psi^*_m}{dR} - \left(\mu_m^2R^2 + 1\right)\hat\psi^*_m = 0 .
\tag{A14}
$$

This is the modified Bessel equation of order 1 in $x = \mu_m R$. The general solution is
$a\,K_1(\mu_mR) + b\,I_1(\mu_mR)$; $K_1$ decays and $I_1$ grows exponentially.

## The radiation-type condition (A15)

The modified Bessel functions obey

$$
K_1'(x) = -K_0(x) - \frac{K_1(x)}{x}, \qquad I_1'(x) = I_0(x) - \frac{I_1(x)}{x}.
$$

Hence, with $x = \mu_mR$,

(eq-6a)=
$$
\frac{d\big(R\,K_1(\mu_mR)\big)}{R\,dR} = -\mu_m K_0(\mu_mR),
\qquad
\frac{d\big(R\,I_1(\mu_mR)\big)}{R\,dR} = +\mu_m I_0(\mu_mR).
\tag*{[6a]}
$$

The decaying solution satisfies $d(R\hat\psi)/R\,dR = -\lambda_m\hat\psi$ and the growing one does not
(it has the opposite sign). So requiring

(eq-a15)=
$$
\frac{d(R\hat\psi^*_m)}{R\,dR} + \lambda_m\hat\psi^*_m = 0 \quad\text{at } R = \hat R,
\qquad
\lambda_m = \frac{\mu_m K_0(\mu_m\hat R)}{K_1(\mu_m\hat R)}
\tag{A15}
$$

eliminates $I_1$ and simulates an infinite domain. $\lambda_m^{-1}$ is the boundary scale of
Fig. 12.

## Discretized in $R$: (A16)

At the outer boundary, column $i = I$ ($R_I = \hat R$) is the last interior column and $I+1$ is a ghost
column. One-sided difference of (A15):

$$
\frac{R_{I+1}\hat\psi^*_{m,I+1} - R_I\hat\psi^*_{m,I}}{R_I\,\Delta R} = -\lambda_m\hat\psi^*_{m,I}
\;\Longrightarrow\;
\hat\psi^*_{m,I+1} = \frac{R_I}{R_{I+1}}\left(1 - \Delta R\,\lambda_m\right)\hat\psi^*_{m,I}.
$$

Multiply by $\mathbf Z_m$, sum over $m$, and use (A12)–(A13):

(eq-a16)=
$$
\boldsymbol\psi^*_{I+1} = \frac{R_I}{R_{I+1}}\left\{\boldsymbol\psi^*_I
\;\boldsymbol{-}\; \Delta R\sum_{m=1}^{J}\lambda_m\,\mathbf Z_m\mathbf Z_m^T\mathbf D\,\boldsymbol\psi^*_I\right\}.
\tag{A16}
$$

**The paper prints "+" before $\Delta R$.** With "+", $\hat\psi$ grows outward: the condition then
selects the $I_1$ solution. See [Errata](errata.md) for a numerical check.

(A16) links every point of the ghost column to every point of column $I$. In the code it is the matrix
`Bmat` $= (R_I/R_{I+1})\,(\mathbf I - \Delta R\,\mathbf P)$ with
$\mathbf P = \sum_m \lambda_m \mathbf Z_m\mathbf Z_m^T\mathbf D$, and it is eliminated from the
linear system when the operator is assembled.

**Consistency requirement.** $\mathbf S$ and $\mathbf D$ must be the far-field limit of the *same*
discrete operator that is used in the interior (page 7), not an independent discretization of (A7).
Otherwise the boundary reflects part of the circulation. `vertical_modes` is built that way.

**Next:** [7. Discrete model](07_discretization.md).

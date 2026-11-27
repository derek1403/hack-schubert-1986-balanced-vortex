# Heating profile

**Result:** the prescribed, time-invariant heat source (1.6)–(1.9) and (4.1), and how its
amplitude is normalized.

**Uses:** [[1a]](#eq-1a) (pseudo-height), [[1c]](#eq-1c) ($\mathbf{Q}$ vs. $\mathcal{Q}$).

**Code:** `q1_profile`, `a_gauss`, `a_ring100`, `horizontal`, `horizontal_integral`, `Heating` in
[`hs86/common.py`](https://github.com/derek1403/hack-schubert-1986-balanced-vortex/blob/main/hs86/common.py).

## Separable form (1.6)

(eq-1-6)=
$$
\frac{\mathbf{Q}}{c_p}(r,z) = a\,Q_1(z)\,e^{-(r/r_0)^2},
\qquad r_0 = 150\ \text{km}.
\tag{1.6}
$$

## Vertical profile (1.7)–(1.8)

An analytic fit to the apparent heat source $Q_1$ of Yanai et al. (1973):

(eq-1-7)=
$$
Q_1(p) = \hat Q\,\sin(\pi\sigma)\,e^{-\alpha\sigma},
\qquad
\sigma \equiv \frac{p - p_T}{p_B - p_T},
\tag{1.7–1.8}
$$

with $p_B = 1000$ mb ($z = 0$) and $p_T = 100$ mb ($z = 14.8$ km). $Q_1 = 0$ at both ends.

**Where is the peak?** $dQ_1/d\sigma = \hat Q\,e^{-\alpha\sigma}\left[\pi\cos(\pi\sigma) - \alpha\sin(\pi\sigma)\right] = 0$ gives

(eq-ha)=
$$
\tan(\pi\sigma_{\max}) = \frac{\pi}{\alpha}.
\tag*{[Ha]}
$$

| Peak | $\hat Q$ (°C day⁻¹) | $\alpha$ | $\sigma_{\max}$ from [Ha] | $p_{\max}$ |
|---|---|---|---|---|
| 500 mb (control) | 7.87 | 0.554 | 0.444 | 500 mb |
| 400 mb | 13.8 | 1.81 | 0.334 | 400 mb |
| 600 mb | 4.52 | −0.554 | 0.556 | 600 mb |

All three values are given in the paper; $\hat Q$ is chosen so that the vertically integrated heating
stays the same (the three agree to < 0.4 %).

## Normalization (1.9)

$a$ is fixed by requiring the area-mean heating inside $r_1 = 250$ km to equal $Q_1(z)$:

$$
\frac{1}{\pi r_1^2}\int_0^{r_1} a\,e^{-(r/r_0)^2}\,2\pi r\,dr = 1
\quad\Longrightarrow\quad
a = \frac{r_1^2}{2\int_0^{r_1} r\,e^{-(r/r_0)^2}dr}.
$$

The integral is $\tfrac12 r_0^2\left[1 - e^{-(r_1/r_0)^2}\right]$, so

(eq-1-9)=
$$
a = \left(\frac{r_1}{r_0}\right)^2\left[1 - e^{-(r_1/r_0)^2}\right]^{-1} = 2.96 .
\tag{1.9}
$$

## Ring heating (4.1)

For the experiments of Figs. 9–10 the heating peaks at $r = r_0$:

(eq-4-1)=
$$
\frac{\mathbf{Q}}{c_p}(r,z) = a\,Q_1(z)\,\frac{r}{r_0}\,e^{\frac12\left[1-(r/r_0)^2\right]},
\qquad r_0 = 100,\ 150,\ 200\ \text{km}.
\tag{4.1}
$$

For $r_0 = 100$ km, $a$ is fixed as in (1.9) (area mean inside 250 km equals $Q_1$). For $r_0 = 150$ and
200 km, $a$ keeps the *domain* total equal to that of the 100 km case. With $x = r/r_0$,

$$
\int_0^\infty a\,x\,e^{\frac12(1-x^2)}\,r\,dr = a\,r_0^2\int_0^\infty x^2 e^{\frac12(1-x^2)}dx
= a\,r_0^2\,\sqrt{\tfrac{\pi e}{2}},
$$

so $a \propto r_0^{-2}$: $a(r_0) = a(100\ \text{km})\,(100\ \text{km}/r_0)^2$.

## Inside the balanced model

The heating is given in physical $r$ but needed on the $(R,Z)$ grid, where one cell can span a very
wide annulus. The cell value is the exact area mean over that annulus,
[[7b]](#eq-7b), using the analytic radial integral

$$
F(r) = \int_0^r h(r')\,r'\,dr', \qquad
F_{\text{gauss}}(r) = \tfrac12 a\,r_0^2\left[1 - e^{-(r/r_0)^2}\right],
$$

$$
F_{\text{ring}}(r) = a\,r_0^2\,e^{1/2}\left[-x\,e^{-x^2/2} + \sqrt{\tfrac{\pi}{2}}\,\mathrm{erf}\!\left(\tfrac{x}{\sqrt2}\right)\right].
$$

$\theta$ in the model is forced by $\mathcal{Q} = \mathbf{Q}/(c_p\Pi)$ [[1c]](#eq-1c) (`Heating.qtheta`).

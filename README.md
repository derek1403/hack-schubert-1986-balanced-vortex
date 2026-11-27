# Hack & Schubert (1986) reproduced: the balanced vortex and its dynamic efficiency

**English** | [中文](README_zh.md)

A complete, runnable reproduction of

> Hack, J. J., and W. H. Schubert, 1986: Nonlinear response of atmospheric vortices to heating by
> organized cumulus convection. *J. Atmos. Sci.*, **43**, 1559–1573.

The paper's central idea: under the same diabatic heating, a stronger vortex converts more of
the heat into kinetic energy. The *dynamic efficiency* η(r, z) is fixed by the instantaneous
vortex structure, and the overlap of η with the heating decides how fast a disturbance spins up.

This repository contains both of the paper's models (a transformed Eliassen balanced model in
potential-radius coordinates, and an axisymmetric primitive-equation model), every experiment
in the paper, all twelve figures, and a list of **pitfalls we hit**. Two of them are errors in
the paper's appendix, and one is that the sounding the paper used is not given anywhere.

**Every equation is derived step by step at [https://derek1403.github.io/hack-schubert-1986-balanced-vortex](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/)**, from the
axisymmetric primitive equations up to the transformed Eliassen equation, the dynamic efficiency and
the far-field boundary condition. Each page links to the equations it builds on, and the code comments
link to the derivation of the equation they implement.

## Results at a glance

Balanced model with the Marshall Islands sounding of Yanai et al. (1973). All figures are produced by
`make`; the paper's original figures are not reproduced here (copyright).

![Tangential wind and dynamic efficiency at 72, 96 and 120 h](docs/img/fig05_v_eta.png)

**Fig. 5 (in the paper's black-and-white layout), heating peak at 500 hPa.** Tangential wind v (left, every 2 m s⁻¹)
and dynamic efficiency η (right, every 0.5 %) at 72, 96 and 120 h. As the vortex spins up, η grows in
the core: the same heating there turns more of its energy into wind.

![Radius of maximum wind and maximum low-level wind for heating peaks at 400, 500, 600 hPa](docs/img/fig03_spinup.png)

**Fig. 3.** The same total heating, peaked at 400, 500 or 600 hPa. A lower peak spins the vortex up much
faster: 15 m s⁻¹ is reached at 119, 75 and 54 h (paper: 120, 84, 60 h).

![System efficiency and kinetic energy for the three heating profiles](docs/img/fig06_efficiency_energy.png)

**Fig. 6.** System efficiency η̄ = C/H and kinetic energy K. η̄ starts at zero (a resting atmosphere
cannot convert heat to wind, [proof](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/energetics/)) and grows as the vortex strengthens, so K
grows faster than linearly.

## Quick start

```bash
conda env create -f environment.yml && conda activate hs86
make            # all experiments + all figures, Yanai (1973) sounding, ~1.5 min on 10 cores
make jordan     # the same with the Jordan (1958) mean tropical sounding (our alternative)
```

Outputs go to `output/<sounding>/` (`data/*.npz`, `figs/` colour figures, `paperstyle/`
black-and-white versions of Figs. 4, 5, 7, 8 in the paper's layout).

To get side-by-side comparisons with the original figures, download the paper yourself (it is
© AMS and not included) and run `python scripts/crop_paper_figs.py path/to/paper.pdf` first.

## What is reproduced

| Fig. | Content | Paper | This reproduction (Yanai sounding) |
|---|---|---|---|
| 1–2 | Linear vs nonlinear PE model, 500 hPa heating | surface pressure ≈ 985 hPa at 120 h | 982.5 hPa; RMW 37 km; v_max 30.9 m/s |
| 3 | Time to reach 15 m/s, heating peak at 400/500/600 hPa | 120 / 84 / 60 h | 119 / 75 / 54 h |
| 4–5 | v(r, z) and η(r, z), 24–120 h | max η "slightly more than 10 %" at 120 h | structure reproduced; max η 14 % (see pitfall 7) |
| 6 | System efficiency η̄ and kinetic energy K | η̄(120 h) ≈ 1.22 / 1.2 / 1.12 % | 1.06 / 1.11 / 0.78 % |
| 7–8 | η at the centre; vortices at 15 m/s | | structure reproduced; upper-core η larger after 96 h |
| 9–10 | Ring heating r₀ = 100 / 150 / 200 km | ~16 / ~8 / ~5 m/s at 120 h | 18.2 / 8.7 / 5.5 m/s |
| 11 | Finite-difference grid | | same grid (50 × 15, ΔR = 20 km, ΔZ = 1 km) |
| 12 | Vertical modes c₁–c₅ | 52.7 / 31.1 / 21.8 / 16.3 / 13.4 m/s | 52.8 / 29.8 / 21.4 / 16.0 / 13.2 m/s |

Jordan (1958) is not cited by HS86; it is a standard mean tropical sounding we keep as an alternative.
With it instead (`make jordan`) winds and timings hardly change, but at 120 h η̄ is 10–23 % lower (0.90 / 0.86 / 0.70 %) and K 7–12 % lower.

## Pitfalls (read these before writing your own)

1. **Appendix (A6) is misprinted: the left-hand side is ∂(r²)/∂T, not ∂r/∂T.** ([derivation](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/errata/)) It follows from
   (2.7) ∂(r²/2)/∂T = Ru* and (2.25) ρu* = −∂ψ*/∂Z, and only r² makes the units consistent
   (ψ* is kg m⁻¹ s⁻¹, so the right-hand side is m² s⁻¹). The model predicts r².
2. **Appendix (A16) has the wrong sign: it must be ψ*_{I+1} = (R_I/R_{I+1}){ψ*_I − ΔR Σ λ_m …}.** ([derivation](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/far-field-boundary/#eq-a16))
   (A14) is a modified Bessel equation; the decaying solution K₁(μR) gives
   (1/R) d(Rψ̂)/dR = −λψ̂, which is (A15). With "+" the boundary selects the growing I₁ solution:
   at R = 1000 km the column-to-column ratio becomes 1.005–1.045 for modes 2–5, instead of the exact
   0.918–0.956 (which "−" reproduces to 0.2 %).
3. **Heating in potential-radius space must be the exact annulus mean.** ([[7b]](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-7b), [[7c]](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-7c)) Where ζ → 0 (outflow), one
   R-cell spans hundreds of km of physical radius. Point-sampling Q there inflates the total heating
   H by ~15 % late in the run, and dK/dt ≠ C. The kinetic energy is likewise integrated analytically
   inside each cell (ζ constant there).
4. **Reconstruct v from angular momentum, not by interpolating v.** ([details](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/)) We use M = fR²/2, PCHIP-interpolated
   in r through the exact cell edges, then v = M/r − fr/2. Interpolating v directly gives saw-toothed
   contours.
5. **Potential vorticity goes to zero in the outflow, and the paper does not say how it was handled.**
   ([why ellipticity needs q > 0](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/transverse-circulation/))
   The transverse-circulation equation (2.26) is elliptic only while q > 0. Above the heating maximum
   q decreases steadily. In the 500 hPa run, a few cells above the core reach the floor after ~100 h
   (600 hPa run: ~80 h). Here q in the elliptic operator is floored at 2 % of its resting value; the
   state itself is not changed (`hs86/balanced.py`, `q_floor`). The floor value does not matter:
   0.5–10 % gives the same η̄, v_max and η.
6. **The sounding.** HS86 used the Marshall Islands mean of Yanai et al. (1973) but did not tabulate it,
   and neither did Yanai et al. Their Fig. 9 shows the mean dry static energy s(p), and θ follows from
   ds = c_p Π dθ. `tools/digitize_yanai_fig9.py` rebuilds `hs86/data/yanai1973_marshall_islands.csv`
   from that figure.
   - Inverting the paper's Fig. 12 (c₁–c₅ and the mode zeros) for N²(z) does **not** work. Matching c_m
     alone has many solutions, and the paper's mode zeros sit ~2 km below what any physical sounding
     gives (`tools/fit_sounding_from_fig12.py`, kept as a documented negative result).
   - The Yanai profile has very weak stability at 10–11 km (N² ≈ 0.5 × 10⁻⁴ s⁻²; the figure is least
     certain there). With it, the nonlinear PE model goes statically unstable at 37 h. The PE runs
     therefore use the profile after one vertical 1-2-1 pass (`yanai_pe`), whose c₁–c₅ are 53.2 / 31.1 /
     21.8 / 16.3 / 13.5 m/s, within 1 % of the paper's table.
7. **η in the upper core is sensitive after ~96 h, while the energetics are not.** Up to 96 h the η field
   matches the paper. After that the outflow above the core approaches zero PV, and the η maximum
   rises to 10–11 km and 14 % (paper: ≈ 10 % near 9 km). Scaling the stratospheric N² by 0.5–4 changes
   that peak between 14 and 35 %, while η̄ and v_max change by < 1 %. HS86 do not document the sounding
   above 125 mb or how near-zero PV was treated.
8. **The paper's Fig. 6 is not self-consistent.** dK/dt = C = η̄H. From the paper's own K curve, η̄
   averaged over 96–120 h is ≈ 0.94 %, but the η̄ panel shows 1.0–1.2 %. No run can match both panels.

## Repository layout

```
hs86/                       the models
  common.py                 constants, pseudo-height, soundings, heating, vertical normal modes
  balanced.py               transformed Eliassen balanced model in (R, Z) + η, η̄, K diagnostics
  pe.py                     axisymmetric primitive-equation model (linear / nonlinear)
  data/yanai1973_marshall_islands.csv
derivations/                step-by-step derivations (Jupyter Book 2 / MyST; `make docs`, published by
                            .github/workflows/derivations.yml to GitHub Pages)
scripts/
  run_experiments.py        all experiments of the paper (+ resolution and sounding checks)
  make_figures.py           colour Figs. 1–12 and auxiliary figures
  make_paperstyle_figures.py, paperstyle.py   Figs. 4, 5, 7, 8 in the paper's black-and-white style
  crop_paper_figs.py        crop the original figures from your own copy of the paper
docs/img/                   the three figures shown above
tools/
  digitize_yanai_fig9.py    rebuild the sounding from Yanai et al. (1973), Fig. 9
  fit_sounding_from_fig12.py  why inverting Fig. 12 does not work
```

## Copyright

The two papers (HS86 and Yanai et al. 1973) are © American Meteorological Society. Neither the PDFs
nor crops of their figures are included. `paper/`, `paper_figs/` and `*.pdf` are git-ignored.
The sounding in `hs86/data/` consists of numbers we digitized from Yanai et al. (1973), Fig. 9;
cite that paper when you use it.

## How to cite

See [CITATION.md](CITATION.md): how to cite this repository, the original paper, the source of the
sounding, and the other references used here (with DOIs).

## License

Code and text: [MIT](LICENSE). The MIT license does not cover the original papers, which are
© American Meteorological Society (see Copyright above).

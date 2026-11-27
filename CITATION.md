# How to cite / 引用方式

[English](#english) | [中文](#中文)

## English

### This repository

If this code, the derivations or the digitized sounding helped your work, please cite the repository:

```bibtex
@software{hack_schubert_1986_balanced_vortex,
  author = {derek1403},
  title  = {hack-schubert-1986-balanced-vortex: a reproduction of Hack and Schubert (1986)
            with step-by-step derivations},
  year   = {2026},
  url    = {https://github.com/derek1403/hack-schubert-1986-balanced-vortex},
  note   = {Derivations: https://derek1403.github.io/hack-schubert-1986-balanced-vortex/}
}
```

**Always cite the original paper as well.** The model, the experiments and the ideas are theirs.

### The original paper

Hack, J. J., and W. H. Schubert, 1986: Nonlinear response of atmospheric vortices to heating by
organized cumulus convection. *J. Atmos. Sci.*, **43**, 1559–1573,
https://doi.org/10.1175/1520-0469(1986)043<1559:NROAVT>2.0.CO;2

```bibtex
@article{hack_schubert_1986,
  author  = {Hack, James J. and Schubert, Wayne H.},
  title   = {Nonlinear Response of Atmospheric Vortices to Heating by Organized Cumulus Convection},
  journal = {Journal of the Atmospheric Sciences},
  year    = {1986},
  volume  = {43},
  number  = {15},
  pages   = {1559--1573},
  doi     = {10.1175/1520-0469(1986)043<1559:NROAVT>2.0.CO;2}
}
```

### If you use the sounding in `hs86/data/`

The numbers were digitized by us from Fig. 9 of Yanai et al. (1973); cite that paper.

Yanai, M., S. Esbensen, and J.-H. Chu, 1973: Determination of bulk properties of tropical cloud
clusters from large-scale heat and moisture budgets. *J. Atmos. Sci.*, **30**, 611–627,
https://doi.org/10.1175/1520-0469(1973)030<0611:DOBPOT>2.0.CO;2

### Other references used in the code and the derivations

- Schubert, W. H., and J. J. Hack, 1983: Transformed Eliassen balanced vortex model. *J. Atmos. Sci.*,
  **40**, 1571–1583, https://doi.org/10.1175/1520-0469(1983)040<1571:TEBVM>2.0.CO;2
  (the balanced model in potential-radius coordinates).
- Hoskins, B. J., and F. P. Bretherton, 1972: Atmospheric frontogenesis models: Mathematical
  formulation and solution. *J. Atmos. Sci.*, **29**, 11–37,
  https://doi.org/10.1175/1520-0469(1972)029<0011:AFMMFA>2.0.CO;2 (pseudo-height coordinate).
- Eliassen, A., 1952: Slow thermally or frictionally controlled meridional circulation in a circular
  vortex. *Astrophys. Norv.*, **5**, 19–60 (the transverse-circulation equation; no DOI).
- Jordan, C. L., 1958: Mean soundings for the West Indies area. *J. Meteor.*, **15**, 91–97,
  https://doi.org/10.1175/1520-0469(1958)015<0091:MSFTWI>2.0.CO;2
  (**not** used by HS86; our alternative sounding, `make jordan`).

All DOIs above were checked against Crossref.

## 中文

### 本 repository

如果這裡的程式、推導或數位化的探空對你的工作有幫助，請引用本 repository（BibTeX 見上方
English 段落的第一個區塊）。**也請一定同時引用原論文**：模式、實驗與想法都是原作者的。

### 原論文

Hack, J. J., and W. H. Schubert, 1986: Nonlinear response of atmospheric vortices to heating by
organized cumulus convection. *J. Atmos. Sci.*, **43**, 1559–1573,
https://doi.org/10.1175/1520-0469(1986)043<1559:NROAVT>2.0.CO;2

### 使用 `hs86/data/` 的探空時

這組數字是我們從 Yanai et al. (1973) 的 Fig. 9 讀圖得到的，請引用該論文
（https://doi.org/10.1175/1520-0469(1973)030<0611:DOBPOT>2.0.CO;2）。

### 其他參考文獻

見上方 English 段落的清單：Schubert & Hack (1983) 位勢半徑座標的平衡模式；Hoskins & Bretherton
(1972) 擬高度座標；Eliassen (1952) 橫向環流方程；Jordan (1958) 是我們自己加的替代探空，
**原論文並沒有使用**。所有 DOI 都已向 Crossref 核對。

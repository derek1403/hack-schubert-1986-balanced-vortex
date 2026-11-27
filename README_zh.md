# 重現 Hack & Schubert (1986)：平衡渦旋與它的動力效率

[English](README.md) | **中文**

這是下面這篇論文完整、可直接執行的重現：

> Hack, J. J., and W. H. Schubert, 1986: Nonlinear response of atmospheric vortices to heating by
> organized cumulus convection. *J. Atmos. Sci.*, **43**, 1559–1573.

論文的核心想法：同樣的非絕熱加熱，渦旋越強，轉成動能的比例越高。*動力效率* η(r, z) 由當下的渦旋
結構決定，η 和加熱重疊得多少，決定擾動增強得多快。

本 repository 包含論文的兩個模式（位勢半徑座標下的轉換 Eliassen 平衡模式，以及軸對稱原始方程模式）、
論文所有實驗、全部 12 張圖，以及一份**我們踩過的坑**。其中兩個是論文附錄的筆誤，一個是論文用的探空
從來沒有公開。

**每一條方程式都在 [https://derek1403.github.io/hack-schubert-1986-balanced-vortex](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/)
逐步推導**：從軸對稱原始方程，一路推到轉換後的 Eliassen 方程、動力效率和遠場邊界條件。每一頁都連回它
用到的式子，程式碼註解也直接連到它所實作的那條式子的推導。（推導網站目前是英文。）

## 結果一覽

平衡模式，Yanai et al. (1973) 的馬紹爾群島探空。以下圖都由 `make` 產生；因版權關係，這裡不放原論文的圖。

![72、96、120 小時的切向風與動力效率](docs/img/fig05_v_eta.png)

**Fig. 5（照原論文黑白版型），加熱峰值在 500 hPa。** 左：切向風 v（每 2 m s⁻¹ 一條）；右：動力效率 η
（每 0.5 % 一條），由上到下為 72、96、120 小時。渦旋增強時，核心的 η 跟著變大：同樣的加熱在那裡有更多
能量變成風。

![加熱峰值在 400、500、600 hPa 時的最大風速半徑與低層最大風速](docs/img/fig03_spinup.png)

**Fig. 3.** 總加熱量相同，峰值分別放在 400、500、600 hPa。峰值越低，渦旋增強得越快：到達 15 m s⁻¹ 的時間
分別是 119、75、54 小時（原文：120、84、60 小時）。

![三種加熱剖面的系統效率與動能](docs/img/fig06_efficiency_energy.png)

**Fig. 6.** 系統效率 η̄ = C/H 與動能 K。η̄ 從零開始（靜止大氣無法把熱轉成風，
[證明](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/energetics/)），隨渦旋增強而變大，
所以 K 比線性成長得更快。

## 快速開始

```bash
conda env create -f environment.yml && conda activate hs86
make            # 所有實驗＋所有圖，Yanai (1973) 探空，10 核約 1.5 分鐘
make jordan     # 同上，改用 Jordan (1958) 平均熱帶探空（我們自己加的替代探空）
```

輸出放在 `output/<探空>/`：`data/*.npz`、`figs/`（彩色圖）、`paperstyle/`（Fig. 4、5、7、8 的原論文黑白版型）。

想要和原圖並排比較的話，請自行下載論文（© AMS，本 repository 不附），先執行
`python scripts/crop_paper_figs.py 論文路徑.pdf`。

## 重現了什麼

| 圖 | 內容 | 原文 | 本重現（Yanai 探空） |
|---|---|---|---|
| 1–2 | 線性 vs 非線性 PE 模式，500 hPa 加熱 | 120 h 地面氣壓 ≈ 985 hPa | 982.5 hPa；RMW 37 km；v_max 30.9 m/s |
| 3 | 到達 15 m/s 的時間，加熱峰值 400/500/600 hPa | 120 / 84 / 60 h | 119 / 75 / 54 h |
| 4–5 | v(r, z) 與 η(r, z)，24–120 h | 120 h η 最大值「略高於 10 %」 | 結構重現；η 最大 14 %（見第 7 個坑） |
| 6 | 系統效率 η̄ 與動能 K | η̄(120 h) ≈ 1.22 / 1.2 / 1.12 % | 1.06 / 1.11 / 0.78 % |
| 7–8 | 中心的 η；15 m/s 時的渦旋 | | 結構重現；96 h 後核心上層 η 偏大 |
| 9–10 | 環狀加熱 r₀ = 100 / 150 / 200 km | 120 h ~16 / ~8 / ~5 m/s | 18.2 / 8.7 / 5.5 m/s |
| 11 | 差分網格 | | 相同（50 × 15，ΔR = 20 km，ΔZ = 1 km） |
| 12 | 垂直模態 c₁–c₅ | 52.7 / 31.1 / 21.8 / 16.3 / 13.4 m/s | 52.8 / 29.8 / 21.4 / 16.0 / 13.2 m/s |

原論文沒有引用 Jordan (1958)；它是常用的平均熱帶探空，我們留作替代選項。改用它（`make jordan`）時風速與
時間幾乎不變，但 120 h 的 η̄ 低 10–23 %（0.90 / 0.86 / 0.70 %），K 低 7–12 %。

## 踩過的坑（自己寫之前先看）

1. **附錄 (A6) 印錯：左邊應該是 ∂(r²)/∂T，不是 ∂r/∂T。**
   （[推導](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/errata/)）
   由 (2.7) ∂(r²/2)/∂T = Ru* 和 (2.25) ρu* = −∂ψ*/∂Z 可得，而且只有 r² 單位才對
   （ψ* 單位是 kg m⁻¹ s⁻¹，右邊因此是 m² s⁻¹）。模式預報的是 r²。
2. **附錄 (A16) 號錯：應為 ψ*_{I+1} = (R_I/R_{I+1}){ψ*_I − ΔR Σ λ_m …}。**
   （[推導](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/far-field-boundary/#eq-a16)）
   (A14) 是修正 Bessel 方程；衰減解 K₁(μR) 滿足 (1/R) d(Rψ̂)/dR = −λψ̂，也就是 (A15)。用「+」時邊界選到的是
   增長解 I₁：在 R = 1000 km，模態 2–5 相鄰兩行的比值變成 1.005–1.045，而精確值是 0.918–0.956
   （「−」可以重現到 0.2 % 以內）。
3. **位勢半徑空間的加熱必須取精確的環面平均。**
   （[[7b]](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-7b)、
   [[7c]](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/#eq-7c)）
   在 ζ → 0 的外流區，一個 R 網格可以跨過好幾百公里的物理半徑。在那裡只取格點上的 Q，積分後期總加熱 H
   會高估約 15 %，dK/dt ≠ C。動能也同樣在每格內解析積分（格內 ζ 為常數）。
4. **v 要從角動量重建，不要直接內插 v。**
   （[說明](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/discretization/)）
   我們把 M = fR²/2 對 r 做 PCHIP 內插（經過精確的格邊），再算 v = M/r − fr/2。直接內插 v 會畫出鋸齒狀的等值線。
5. **外流區的位渦會趨近零，原文沒說怎麼處理。**
   （[為什麼橢圓性需要 q > 0](https://derek1403.github.io/hack-schubert-1986-balanced-vortex/transverse-circulation/)）
   橫向環流方程 (2.26) 只有在 q > 0 時是橢圓型。加熱最大值以上 q 會持續減小。500 hPa 那組在約 100 h 後
   （600 hPa 那組約 80 h）核心上方有幾格碰到下限。這裡只在橢圓算子裡把 q 設下限為靜止值的 2 %，狀態本身
   不改（`hs86/balanced.py`，`q_floor`）。下限取 0.5–10 % 結果都一樣：η̄、v_max、η 都不變。
6. **探空。** 原文用 Yanai et al. (1973) 的馬紹爾群島平均探空，但沒有列表，Yanai et al. 也沒有。他們的
   Fig. 9 畫了平均乾靜能 s(p)，由 ds = c_p Π dθ 就能得到 θ。`tools/digitize_yanai_fig9.py` 從那張圖重建
   `hs86/data/yanai1973_marshall_islands.csv`。
   - 用原文 Fig. 12（c₁–c₅ 與模態零點）反推 N²(z) **行不通**。只對 c_m 有很多組解，而原文的模態零點比任何
     物理上合理的探空低約 2 km（`tools/fit_sounding_from_fig12.py`，留作失敗紀錄）。
   - Yanai 探空在 10–11 km 的穩定度很弱（N² ≈ 0.5 × 10⁻⁴ s⁻²，正是讀圖最不確定的地方）。用它的話，非線性
     PE 模式在 37 h 變成靜力不穩定。所以 PE 模式用垂直 1-2-1 平滑一次的版本（`yanai_pe`），它的 c₁–c₅ 是
     53.2 / 31.1 / 21.8 / 16.3 / 13.5 m/s，和原文的表都差不到 1 %。
7. **96 h 後核心上層的 η 很敏感，能量學卻不敏感。** 96 h 以前 η 場和原文一致。之後核心上方的外流位渦趨近零，
   η 的最大值升到 10–11 km、14 %（原文：約 9 km、≈ 10 %）。把平流層 N² 乘以 0.5–4，這個峰值在 14–35 % 之間
   變動，但 η̄ 和 v_max 變化不到 1 %。原文沒有交代 125 mb 以上的探空，也沒說位渦趨近零時怎麼處理。
8. **原文 Fig. 6 本身前後不一致。** dK/dt = C = η̄H。用原文自己的 K 曲線算，96–120 h 平均 η̄ ≈ 0.94 %，
   但 η̄ 的那一格畫的是 1.0–1.2 %。沒有任何一次積分能同時對上兩格。

## 檔案結構

```
hs86/                       模式本體
  common.py                 常數、擬高度、探空、加熱、垂直正則模態
  balanced.py               (R, Z) 中的轉換 Eliassen 平衡模式＋η、η̄、K 診斷
  pe.py                     軸對稱原始方程模式（線性／非線性）
  data/yanai1973_marshall_islands.csv
derivations/                逐步推導網站（Jupyter Book 2 / MyST；`make docs`，由
                            .github/workflows/derivations.yml 發布到 GitHub Pages）
scripts/
  run_experiments.py        論文所有實驗（＋解析度與探空檢驗）
  make_figures.py           彩色 Fig. 1–12 與輔助圖
  make_paperstyle_figures.py, paperstyle.py   原論文黑白版型的 Fig. 4、5、7、8
  crop_paper_figs.py        從你自己的論文 PDF 裁出原圖
docs/img/                   上面那三張圖
tools/
  digitize_yanai_fig9.py    從 Yanai et al. (1973) Fig. 9 重建探空
  fit_sounding_from_fig12.py  為什麼從 Fig. 12 反推行不通
```

## 版權

兩篇論文（HS86 與 Yanai et al. 1973）的版權屬於 American Meteorological Society。本 repository 不含 PDF，
也不含原圖的裁切；`paper/`、`paper_figs/`、`*.pdf` 都被 git 忽略。`hs86/data/` 的探空是我們從
Yanai et al. (1973) Fig. 9 讀出的數字，使用時請引用該論文。

## 如何引用

見 [CITATION.md](CITATION.md)：怎麼引用本 repository、原論文、探空來源，以及這裡用到的其他文獻（附 DOI）。

## 授權

程式碼與文字採 [MIT](LICENSE) 授權。MIT 授權不涵蓋原論文，原論文版權屬於 American Meteorological Society
（見上方「版權」）。

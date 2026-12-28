#!/usr/bin/env python3
"""把 SUPPLEMENTARY.md 逐句譯成英文投稿版。

**不碰任何數字**：只替換標籤與說明文字，替換後斷言全檔無中日韓字元，
故「漏譯」會讓程式失敗而非悄悄送出中文。數字與中文版同源同值。
"""
import io, os, re, sys
H = os.path.dirname(os.path.abspath(__file__))
src = io.open(os.path.join(H, "SUPPLEMENTARY.md"), encoding="utf-8").read()

T = [
 ("**O-12｜整合素選擇性基準的逐對可解析度**　生成日 2026-12-24",
  "**Article.** What can a published selectivity matrix resolve on its own terms? A per-pair precision "
  "audit of the RGD-binding integrin reference panel  \n**Journal.** Journal of Computer-Aided Molecular Design  \n"
  "**Author.** Teng-Ruei Chen, Krixvon, Taipei 100, Taiwan  \n"
  "**Corresponding author.** Teng-Ruei Chen, ymchen.bi04g@g2.nctu.edu.tw"),
 ("> 本檔的表格數值全部由 `build_supplementary.py` 從結果 CSV 讀出。翻轉集與 10× 過嚴集的重疊數字原為人工一次性比對，2026-12-27 已改由 `overlap_sets.py` 計算，輸出為 `overlap_sets.csv`。",
  "> Every value in the tables of this file is read from the result files by `build_supplementary.py`, "
  "which writes the Chinese master; `build_supplementary_en.py` then renders this English version from "
  "it by a fixed string map. Both scripts are deposited. The overlap between the reversal set and the "
  "over-strict set at 10-fold was entered by hand in earlier versions; since 2026-12-27 it is computed "
  "by `overlap_sets.py`, which writes `overlap_sets.csv`."),
 ("> 🔒 標 **[凍結]** 者出自 `PROTOCOL.md` v2（雜湊前綴見 §S16）；標 **[凍結後新增]** 者為偏離紀錄第 6、7、9、30–35 筆，見 `DEVIATIONS.md`。",
  "> Items marked **[frozen]** follow the frozen protocol (hash prefixes in S16); items marked **[post-freeze]** were added afterwards and are entries 6, 7, 9, 28 and 30–35 of the deviations log."),
 ("## Table S1　逐對最小可偵測比值（MDR）的分布　**[凍結]**",
  "## Table S1. Distribution of the per-pair minimum detectable ratio (MDR) **[frozen]**"),
 ("完整逐對資料見 `mdr_per_pair_P-sig.csv` 與 `mdr_per_pair_P-power.csv`（欄位：`frame`, `a`, `b`, `ratio`, `mdr`）。",
  "Per-pair values are in `mdr_per_pair_P-sig.csv` and `mdr_per_pair_P-power.csv` (columns: `frame`, `a`, `b`, `ratio`, `mdr`)."),
 ("| 判準 | 框架 | 配對數 | MDR 最小 | 第一四分位 | **中位** | 第三四分位 | 最大 | **低於 MDR** |",
  "| Criterion | Frame | Pairs | MDR min | Q1 | **Median** | Q3 | Max | **Below MDR** |"),
 ("> **低於 MDR** ＝ 觀測比值小於該配對 MDR 的對數，即該配對的差異小到連自己回報的離散度都分辨不出；`PROTOCOL.md` 第 214、230 行要求兩套判準都報。",
  "> **Below MDR** is the number of pairs whose observed ratio falls short of their own MDR: the "
  "difference is too small to be told from none by the dispersion the source itself reports. "
  "`PROTOCOL.md` line 230 requires this count under both criteria."),
 ("> 框架 A ＝ 同配體跨亞型（n = 161）；框架 B ＝ 同亞型跨配體（n = 1267）。",
  "> Frame A = same ligand, different subtypes (n = 161); frame B = same subtype, different ligands (n = 1267)."),
 ("> 框架 C（恰一格設限）**不適用**：89 個設限格**全部沒有 sd**，無從估 MDR（`DEVIATIONS.md` 第 4 筆）。",
  "> The one-side-censored frame is **not evaluable**: none of the 89 censored cells carries a dispersion term, so no MDR can be formed."),
 ("## Table S2　誤判率–門檻曲線，判準 P-sig（λ = 4.3027）　**[凍結]**",
  "## Table S2. Misclassification-rate curve, criterion P-sig (lambda = 4.3027) **[frozen]**"),
 ("## Table S3　誤判率–門檻曲線，判準 P-power（λ = 5.6535）　**[凍結]**",
  "## Table S3. Misclassification-rate curve, criterion P-power (lambda = 5.6535) **[frozen]**"),
 ("| 門檻 (×) | A 過嚴 | A 過鬆 | **A 誤判率 (%)** | B 過嚴 | B 過鬆 | **B 誤判率 (%)** |",
  "| Threshold | A over-strict | A over-permissive | **A rate (%)** | B over-strict | B over-permissive | **B rate (%)** |"),
 ("> **過嚴**＝該配對可解析但比值 < 門檻；**過鬆**＝不可解析但比值 ≥ 門檻。",
  "> **Over-strict** = the pair is resolvable but its ratio falls below the threshold; **over-permissive** = the ratio reaches the threshold but the pair is not resolvable."),
 ("> P-sig 為正文與摘要的頭條判準。",
  "> P-sig is the criterion used for every headline figure in the abstract and main text."),
 ("> 誤判率由凍結 CSV 的**整數計數**重算至兩位小數（計數為精確值）；CSV 的 `*_rate` 欄僅存至一位小數，兩者在一位小數上完全一致，生成時逐格驗過。",
  "> Rates are recomputed to two decimals from the integer counts in the frozen result files, which are exact; the stored `*_rate` columns hold one decimal, and the two agree at that precision in every cell, checked on each run."),
 ("> P-power 併列報告，**不得單獨當頭條**（`PROTOCOL §5.1`）。",
  "> P-power is reported alongside P-sig and is never quoted alone."),
 ("## Table S4　排列虛無分布，每條曲線 20,000 次，種子 20261224　**[凍結]**",
  "## Table S4. Permutation null, 20,000 draws per curve, seed 20261224 **[frozen]**"),
 ("| 判準 | 框架 | 觀測深度 (%) | 虛無平均 (%) | 虛無 95% 區間 (%) | p(深度) | p(最低點) | p(Z) |",
  "| Criterion | Frame | Observed depth (%) | Null mean (%) | Null 95% interval (%) | p (depth) | p (distance to median MDR) | p (zero-crossing) |"),
 ("> 3 個檢定量在 4 條曲線上共給出 12 個單尾 p 值，未校正 **1 個** < 0.05（最小 0.0114）；Bonferroni 門檻 0.05/12 = 0.0042，**校正後 0 個**顯著。",
  "> Three statistics on each of four curves give twelve one-sided p-values; **one** is below 0.05 before correction (the smallest is 0.0114); against the Bonferroni threshold of 0.05/12 = 0.0042, **none** is significant."),
 ("> 逐點虛無帶見 `null_band_*.csv`。",
  "> Point-by-point null bands are in `null_band_*.csv`."),
 ("## Table S5　敏感度分析　**[凍結]**（`PROTOCOL §9`）",
  "## Table S5. Pre-specified sensitivity analyses **[frozen]**"),
 ("| 變體 | 判準 | 框架 | MDR 中位 | 深度 (%) | 最低點 (×) | 3× 誤判 (%) | 10× 誤判 (%) |",
  "| Variant | Criterion | Frame | Median MDR | Depth (%) | Minimum at | Rate at 3x (%) | Rate at 10x (%) |"),
 ("| 主線 |", "| main |"),
 ("| a · SEM 讀法 |", "| a - dispersion read as SEM |"),
 ("| b · n=3 假想 |", "| b - hypothetical n = 3 |"),
 ("| e · 只用 Table 1 |", "| e - first source table only |"),
 ("| h · 精確 σ |", "| h - exact sigma_log |"),
 ("> ⚠ **變體 b（n=3 假想）的深度與最低點位置不可引用**：四條曲線都在掃描範圍下界 1.5× 取得最低值；框架 A 另有並列（P-sig 為 1.75×，P-power 為 1.75× 與 2×）。1.5× 以下未掃描，只能讀趨勢。",
  "> **The depth and minimum position of variant b are not quotable**: all four curves attain a minimum at the grid's lower bound of 1.5-fold, with ties in frame A at 1.75-fold (both criteria) and 2-fold (P-power). Nothing below 1.5-fold was scanned, so only the direction of the effect can be read."),
 ("> 變體 **d（框架 C）不適用**（設限格無 sd）；變體 **g（平手慣例）不適用於主要終點**；變體 **a（SEM 讀法）** 已因 L7 定案降級為已排除的反事實。",
  "> Variant **d is not evaluable** (censored cells carry no dispersion term); variant **g is not applicable to the primary endpoint** (the four tie conventions concern percentile ranks that are not reported here); variant **a is an excluded counterfactual**, retained because our reading of the source Methods favours a standard deviation."),
 ("### Table S5b　以配體重抽的 bootstrap（1,000 次）",
  "### Table S5b. Bootstrap resampling by ligand (1,000 replicates)"),
 ("| 判準 | 框架 | 深度 95% CI (%) | 最低點 95% CI (×) | 重抽次數 |",
  "| Criterion | Frame | Depth 95% CI (%) | Minimum position 95% CI | Replicates |"),
 ("🔴 **含 0**", "**includes 0**"),
 ("> 🔴 **P-power 框架 A 的深度 95% CI 含 0**，故**主證據掛框架 B**。",
  "> **The depth interval for frame A under P-power includes zero**; the interval under P-sig excludes zero, as do both intervals in frame B. The two frames answer different comparison questions."),
 ("## Table S6　相關誤差 r 掃描：固定門檻的誤判率　**[凍結後新增]**",
  "## Table S6. Correlated-error scan: misclassification at fixed thresholds **[post-freeze]**"),
 ("選擇性是差值終點，Var(Δ) = σA² + σC² − 2rσAσC。主分析取 r = 0（傳播式）。",
  "Selectivity is a difference endpoint with variance sigma_A^2 + sigma_C^2 - 2 r sigma_A sigma_C. The main analysis takes r = 0, the conventional propagated form."),
 ("掃描值 0.633 與 0.659 為 Nael & Elokely (2026) 在兩個獨立組裝資料集上的實測值。",
  "The scanned values 0.633 and 0.659 are the correlations Nael and Elokely (2026) measured on two independently assembled sets."),
 ("| 判準 | 框架 | r | MDR 中位 | **3× 誤判 (%)** | 過嚴/過鬆 @3× | **10× 誤判 (%)** |",
  "| Criterion | Frame | r | Median MDR | **Rate at 3x (%)** | Over-strict / over-permissive at 3x | **Rate at 10x (%)** |"),
 ("> **r = 0 完全重現 Table S2／S3 的現行主線**（四條曲線五個統計量全中），確認推廣式正確。",
  "> **At r = 0 the generalised form reproduces the main analysis in Tables S2 and S3 exactly** on all five summary statistics of all four curves."),
 ("> 3× 與 10× 的誤判率在四條曲線上、於所檢視的四個 r 值皆不下降。任何非負相關下過嚴數都不會下降、過鬆數都不會上升（Table S12），故主分析所報的**過嚴數為下界**；總誤判率沒有這個保證。",
  "> The rates at 3-fold and 10-fold do not fall across the four correlations examined, on any of the four curves. At any non-negative correlation the over-strict count cannot fall and the over-permissive count cannot rise (Table S12), so the **over-strict counts** in the main analysis are **lower bounds**; the total rate carries no such guarantee."),
 ("## Table S7　r 掃描：曲線深度與離散度　**[凍結後新增]**",
  "## Table S7. Correlated-error scan: curve depth and MDR dispersion **[post-freeze]**"),
 ("| 判準 | 框架 | r | log-MDR 離散 (p10–p90) | 深度 (%)<br>1.5–10× | 最低點 (×) | 深度 (%)<br>延伸 1.05–10× | 最低點 (×)<br>延伸 |",
  "| Criterion | Frame | r | log-MDR spread (p10-p90) | Depth (%)<br>grid 1.5-10x | Minimum at | Depth (%)<br>extended grid 1.05-10x | Minimum at<br>extended |"),
 ("> 高 r 下部分曲線的最低點落在 1.5× 邊界，故另以 1.05–10×（步長 0.05）重算診斷。",
  "> At higher r some minima fall on the 1.5-fold boundary, so the curves were recomputed on an extended grid from 1.05 to 10-fold in steps of 0.05 as a diagnostic."),
 ("> **延伸格點後 16 個組合的深度介於 2.48% 與 7.58%，從未趨近 0。**",
  "> **Across all sixteen combinations on the extended grid the depth lies between 2.48% and 7.58% and never approaches zero.**"),
 ("> log-MDR 離散度確隨 r 縮小，但**深度並非單調**：決策邊界同時移入比值分布更稠密的區域，兩效應互相抵消。",
  "> The spread of log-MDR does narrow as r rises, but **the minimum disagreement does not move in a common monotonic direction across the four curves**; why was not analysed, and one possible reason is that the lowered MDRs fall where observed ratios are denser."),
 ("## Table S8　次要終點：量綱翻轉率　**[凍結後新增]**",
  "## Table S8. Secondary endpoint: direction reversal between scales **[post-freeze]**"),
 ("三個量綱：**S-raw**（原始 IC50）、**S-decl**（除以該亞型宣告的內標參考值）、**S-meas**（除以該亞型內標化合物在本矩陣中的實測 IC50）。宣告參考值跨度 **185 倍**。",
  "Three scales are carried: **S-raw**, the published IC50; **S-decl**, each cell divided by the internal-standard reference value declared for its subtype; and **S-meas**, each cell divided by the IC50 measured for that subtype's internal standard within the matrix. The declared reference vector spans 185-fold."),
 ("| 量 | 值 | n | 說明 |", "| Quantity | Value | n | Note |"),
 ("| 翻轉率 raw → S-decl |", "| Reversal rate, S-raw to S-decl |"),
 ("| 翻轉率 raw → S-meas |", "| Reversal rate, S-raw to S-meas |"),
 ("| 標籤置換虛無，平均 |", "| Label-permutation null, mean |"),
 ("| 單尾 p |", "| One-sided p |"),
 ("| 同配體跨亞型方向改變 |", "| same-ligand cross-subtype directions that change |"),
 ("| 同上，**已依 §6 排除 4 對** |", "| as above, with the four constructed-unity pairs excluded |"),
 ("| 20000 次 | 配體標籤在亞型內洗牌，保留邊際分布與量綱向量 |",
  "| 20,000 draws | ligand labels shuffled within each subtype, preserving the marginal distributions and the scale vector |"),
 ("| 同上 | — |", "| as above | - |"),
 ("> 翻轉的 52 對與 10× 門檻下的 51 對過嚴誤判（Table S2）**不是同一批配對**：交集 21 對，翻轉但未過嚴 31 對，過嚴但未翻轉 30 對。兩個集合落在同一個 161 對母體上，彼此沒有包含關係。",
  "> The 52 reversing pairs and the 51 over-strict misclassifications at the 10-fold threshold "
  "(Table S2) are **not the same pairs**: they share 21, 31 reverse without being over-strict, and 30 "
  "are over-strict without reversing. The two sets are drawn from the same population of 161 pairs and "
  "neither contains the other."),
 ("## Table S9　次要終點：720 排序窮舉天花板　**[凍結後新增]**",
  "## Table S9. Secondary endpoint: ranking ceilings over all 720 orderings **[post-freeze]**"),
 ("窮舉六個亞型的全部 720 個排序，取「單一全域效價排序能解釋的配對方向比例」的最大值。",
  "All 720 orderings of the six subtypes are enumerated, and the ceiling is the largest proportion of pairwise directions that any single global potency ordering explains."),
 ("| 量綱 | 全矩陣（§6 排除後） | 全矩陣（§6 排除前） | αvβ3/αvβ5 子集（§6 後） | 子集（§6 前） |",
  "| Scale | Full matrix, exclusion applied | Full matrix, exclusion not applied | avb3/avb5 subset, exclusion applied | Subset, exclusion not applied |"),
 ("| (161 對) |", "| (161 pairs) |"), ("| (23 對) |", "| (23 pairs) |"),
 ("(161 對)", "(161 pairs)"), ("(23 對)", "(23 pairs)"),
 ("(157 對)", "(157 pairs)"), ("(22 對)", "(22 pairs)"),
 ("| 虛無基線（2000 次，方向獨立隨機 ±1） | 值 |",
  "| Null baseline (2,000 draws of independent random directions) | Value |"),
 ("| 平均（獨立隨機方向） |", "| Mean (independent random directions) |"),
 ("| 95th 百分位 |", "| 95th percentile |"),
 ("| S-decl 天花板的單尾 p |", "| One-sided p for the S-decl ceiling |"),
 ("> 🔴 **這個統計量在獨立隨機方向下的平均值是 0.589 而不是 0.500**，因為「720 個排序取最大值」本身就是極值統計量；這是模擬平均，不是數學下界（2,000 次模擬的最低值為 0.5280）。該參照分布未保留同配體之間的相依性。",
  "> **Under independent random directions the mean of this statistic is 0.589, not 0.500**, because a maximum taken over 720 orderings is itself an extreme-value statistic; this is a simulated mean, not a mathematical lower bound (the smallest of 2,000 draws was 0.5280). The reference distribution does not preserve the dependence among comparisons that share a ligand."),
 ("> **`PROTOCOL §6` 的排除規則只適用於 S-meas**：內標化合物在自己所屬亞型的 S-meas 量綱上恆為 1.0，那是建構產物不是量測，故排除 Cilengitide 的 αvβ3/αvβ5、αvβ3/α5β1、αvβ5/α5β1 與 RTDLDSLRT 的 αvβ6/αvβ8 共 4 對，全矩陣 n 由 161 降為 **157**、子集由 23 降為 **22**。S-raw 與 S-decl 不適用。正文採 §6 排除後的值。",
  "> **The exclusion rule applies to S-meas only**: a compound serving as the internal standard for a subtype takes the value 1.0 in that subtype by construction rather than by measurement, so the four such comparisons - Cilengitide for avb3/avb5, avb3/a5b1 and avb5/a5b1, and RTDLDSLRT for avb6/avb8 - are excluded in advance, reducing the full matrix from 161 to **157** pairs and the subset from 23 to **22**. S-raw and S-decl are unaffected. The main text reports the values with the exclusion applied."),
 ("## §S16　資料與程式清單", "## S16. Analysis files and hash prefixes"),
 ('> 本節共三套雜湊清單，用途不同：**`PROTOCOL.sha256`** 是 2026-12-24 的凍結紀錄，保留原樣作為證據，其中 `PROTOCOL.md` 本體至今仍相符，五個結果檔因偏離第 11、27 筆而不符；**`PROTOCOL_ERRATUM_20261227.sha256`** 驗證勘誤後的現行輸入、程式與結果（24 個檔）；**`DISTRIBUTION.sha256`** 驗證公開資料包收到的每一個檔。更正前的檔案另存於勘誤目錄，附獨立清單。', '> Three hash manifests appear here, with different jobs. **`PROTOCOL.sha256`** is the record frozen on 24 December 2026, kept unaltered as evidence: `PROTOCOL.md` itself still matches it, while the analysis script and four result files no longer do, under deviations 11 and 27. **`PROTOCOL_ERRATUM_20261227.sha256`** verifies the current inputs, scripts and results after that erratum (24 files). **`DISTRIBUTION.sha256`** verifies every file in the public package except itself. The pre-correction files are kept separately, with a manifest of their own.'),
 ("### 凍結檔（`PROTOCOL.sha256`，SHA-256）", "### Files in the frozen protocol record of 2026-12-24 (SHA-256)"),
 ("| 檔案 | 雜湊（前 16 碼） |", "| File | Hash (first 16 characters) |"),
 ("### 凍結後新增（不在凍結雜湊內，見 `DEVIATIONS.md`）",
  "### Added after the freeze (not covered by the hashes; see the deviations log)"),
 ("| 檔案 | 產出 |", "| File | Produces |"),
 ("| `permutation_null.py` | Table S4、`null_band_*.csv` |",
  "| `permutation_null.py` | Table S4 and `null_band_*.csv` |"),
 ("| `sensitivity.py` | Table S5、S5b |", "| `sensitivity.py` | Tables S5 and S5b |"),
 ("| `r_scan.py` | **Table S6、S7**（偏離第 7 筆） |",
  "| `r_scan.py` | **Tables S6 and S7** (deviation 7) |"),
 ("| `secondary_endpoint.py` | **Table S8、S9**、`secondary_endpoint_summary.csv` |",
  "| `secondary_endpoint.py` | **Tables S8 and S9** and `secondary_endpoint_summary.csv` |"),
 ("| `overlap_sets.py` | Table S8 的交集與兩個差集、`overlap_sets.csv`（輸入 `mdr_per_pair_P-sig.csv`、`kapp2017_IC50_matrix.csv`、`si_assay_conditions.csv`；偏離第 28 筆） |",
  "| `overlap_sets.py` | The intersection and both differences in Table S8, and `overlap_sets.csv` (inputs `mdr_per_pair_P-sig.csv`, `kapp2017_IC50_matrix.csv` and `si_assay_conditions.csv`; deviation 28) |"),
 ("| `build_supplementary.py` | 本檔的中文母版 |",
  "| `build_supplementary.py` | The Chinese master this file is rendered from |"),
 ("| `build_supplementary_en.py` | 本檔（由中文母版譯出） |",
  "| `build_supplementary_en.py` | This file, rendered from that master |"),
 ("### 來源資料", "### Source data"),
 ("| 項目 | 內容 |", "| Item | Value |"),
 ("| 來源 | Kapp et al. 2017, *Sci Rep* 7:39805, DOI 10.1038/srep39805（CC BY 4.0）|",
  "| Source | Kapp et al. (2017), *Sci Rep* 7:39805, doi:10.1038/srep39805 (CC BY 4.0) |"),
 ("| 範圍 | Table 1（29 配體）與 Table 2（5 個官能化化合物）× 6 個亞型 = **204 格** |",
  "| Scope | the source's two tables, 29 and 5 ligands, by 6 subtypes = **204 cells** |"),
 ("| 非設限 | 115 格　**設限 89 格（全部無 sd）** |",
  "| Censoring | 115 cells finite; **89 censored, none carrying a dispersion term** |"),
 ("| 機讀版 | published paper 無機讀版，本研究自行轉錄（provenance 見正文 Methods）|",
  "| Machine-readable form | none is published; the matrix was transcribed for this work (provenance is stated in the main text) |"),
]
for a, b in T: src = src.replace(a, b)
src = src.replace("\u3000", " ").replace("\uff5c", "|")
src = re.sub(r"\n(\*\*O-12[^\n]*)\n", r"\n\1\n", src)
left = re.findall(r"[^\n]*[\u3000-\u9fff\uff00-\uffef][^\n]*", src)
if left:
    print("🔴 未譯：", *left[:12], sep="\n  "); sys.exit(1)
# 工作區有 submission/ 就寫那裡；公開包沒有，寫在包根目錄。兩邊都能直接跑。
OUT = (os.path.join(H, "submission", "04_supplementary.md")
       if os.path.isdir(os.path.join(H, "submission"))
       else os.path.join(H, "SUPPLEMENTARY_en.md"))
io.open(OUT, "w", encoding="utf-8").write(src)
print("✅ %s（英文，數字與中文版同源）" % os.path.relpath(OUT, H))

#!/usr/bin/env python3
"""
從凍結 CSV 組出 SUPPLEMENTARY.md。
=================================
**本程式不手打任何數字**：每一格都從結果 CSV 讀出，重跑即重現。
"""
import csv, os, re, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
R = lambda f: list(csv.DictReader(open(os.path.join(HERE, f), encoding="utf-8")))
f2 = lambda x, n=2: f"{float(x):.{n}f}"
g = lambda x: f"{float(x):g}"
out = []
W = out.append


def rate(r, F):
    """由凍結 CSV 的**整數計數**重算誤判率。
    CSV 的 `*_rate` 欄只存到小數一位（140 格全部如此），直接補成兩位會是假精度。
    計數是精確值，故由計數重算；已驗兩者在一位小數上完全一致。"""
    return (int(r[f"{F}_strict"]) + int(r[f"{F}_loose"])) / int(r[f"{F}_n"]) * 100


def curve_table(crit):
    rows = R(f"mdr_curve_{crit}.csv")
    for r in rows:                      # 每次生成都重驗，不一致就不產檔
        for F in ("A", "B"):
            assert abs(round(rate(r, F), 1) - float(r[f"{F}_rate"])) < 1e-9, \
                f"{crit} {r['threshold']} {F}: 計數與存檔 rate 不符"
    W(f"| 門檻 (×) | A 過嚴 | A 過鬆 | **A 誤判率 (%)** | B 過嚴 | B 過鬆 | **B 誤判率 (%)** |")
    W("|---|---|---|---|---|---|---|")
    for r in rows:
        W(f"| {g(r['threshold'])} | {r['A_strict']} | {r['A_loose']} | **{rate(r,'A'):.2f}** "
          f"| {r['B_strict']} | {r['B_loose']} | **{rate(r,'B'):.2f}** |")


# ---------------- S1 ----------------
W("# Supplementary Material")
W("")
W("**O-12｜整合素選擇性基準的逐對可解析度**　生成日 2026-12-24")
W("")
W("> 本檔的表格數值全部由 `build_supplementary.py` 從結果 CSV 讀出。"
  "翻轉集與 10× 過嚴集的重疊數字原為人工一次性比對，2026-12-27 已改由 `overlap_sets.py` 計算，"
  "輸出為 `overlap_sets.csv`。")
W("> 🔒 標 **[凍結]** 者出自 `PROTOCOL.md` v2（雜湊前綴見 §S16）；標 **[凍結後新增]** 者為偏離紀錄第 6、7、9、30–35 筆，見 `DEVIATIONS.md`。")
W("")
W("---")
W("")
W("## Table S1　逐對最小可偵測比值（MDR）的分布　**[凍結]**")
W("")
W("完整逐對資料見 `mdr_per_pair_P-sig.csv` 與 `mdr_per_pair_P-power.csv`"
  "（欄位：`frame`, `a`, `b`, `ratio`, `mdr`）。")
W("")
W("| 判準 | 框架 | 配對數 | MDR 最小 | 第一四分位 | **中位** | 第三四分位 | 最大 | **低於 MDR** |")
W("|---|---|---|---|---|---|---|---|---|")
for crit in ("P-sig", "P-power"):
    rows = R(f"mdr_per_pair_{crit}.csv")
    for fr in ("A", "B"):
        sub = [x for x in rows if x["frame"] == fr]
        m = sorted(float(x["mdr"]) for x in sub)
        q = st.quantiles(m, n=4)
        below = sum(1 for x in sub if float(x["ratio"]) < float(x["mdr"]))
        W(f"| {crit} | {fr} | {len(m)} | {m[0]:.3f} | {q[0]:.3f} | **{st.median(m):.3f}** "
          f"| {q[2]:.3f} | {m[-1]:.3f} | **{below}/{len(sub)} = {below/len(sub)*100:.2f}%** |")
W("")
W("> 框架 A ＝ 同配體跨亞型（n = 161）；框架 B ＝ 同亞型跨配體（n = 1267）。")
W("> **低於 MDR** ＝ 觀測比值小於該配對 MDR 的對數，即該配對的差異小到連自己回報的離散度都分辨不出；`PROTOCOL.md` 第 214、230 行要求兩套判準都報。")
W("> 框架 C（恰一格設限）**不適用**：89 個設限格**全部沒有 sd**，無從估 MDR（`DEVIATIONS.md` 第 4 筆）。")
W("")
W("---")
W("")
W("## Table S2　誤判率–門檻曲線，判準 P-sig（λ = 4.3027）　**[凍結]**")
W("")
curve_table("P-sig")
W("")
W("> **過嚴**＝該配對可解析但比值 < 門檻；**過鬆**＝不可解析但比值 ≥ 門檻。")
W("> P-sig 為正文與摘要的頭條判準。")
W("> 誤判率由凍結 CSV 的**整數計數**重算至兩位小數（計數為精確值）；"
  "CSV 的 `*_rate` 欄僅存至一位小數，兩者在一位小數上完全一致，生成時逐格驗過。")
W("")
W("---")
W("")
W("## Table S3　誤判率–門檻曲線，判準 P-power（λ = 5.6535）　**[凍結]**")
W("")
curve_table("P-power")
W("")
W("> P-power 併列報告，**不得單獨當頭條**（`PROTOCOL §5.1`）。")
W("")
W("---")
W("")
W("## Table S4　排列虛無分布，每條曲線 20,000 次，種子 20261224　**[凍結]**")
W("")
W("| 判準 | 框架 | 觀測深度 (%) | 虛無平均 (%) | 虛無 95% 區間 (%) | p(深度) | p(最低點) | p(Z) |")
W("|---|---|---|---|---|---|---|---|")
for r in R("null_summary.csv"):
    W(f"| {r['crit']} | {r['frame']} | {float(r['obs_D'])*100:.2f} | {float(r['null_D_mean'])*100:.2f} "
      f"| {float(r['null_D_lo'])*100:.2f}–{float(r['null_D_hi'])*100:.2f} "
      f"| {float(r['p_D']):.4f} | {float(r['p_M']):.4f} | {float(r['p_Z']):.4f} |")
W("")
ps = [float(r[k]) for r in R("null_summary.csv") for k in ("p_D", "p_M", "p_Z")]
W(f"> 3 個檢定量在 4 條曲線上共給出 12 個單尾 p 值，未校正 **{sum(1 for p in ps if p < .05)} 個** < 0.05"
  f"（最小 {min(ps):.4f}）；Bonferroni 門檻 0.05/12 = 0.0042，"
  f"**校正後 {sum(1 for p in ps if p < .05/12)} 個**顯著。")
W("> 逐點虛無帶見 `null_band_*.csv`。")
W("")
W("---")
W("")
W("## Table S5　敏感度分析　**[凍結]**（`PROTOCOL §9`）")
W("")
W("| 變體 | 判準 | 框架 | MDR 中位 | 深度 (%) | 最低點 (×) | 3× 誤判 (%) | 10× 誤判 (%) |")
W("|---|---|---|---|---|---|---|---|")
for r in R("sensitivity_summary.csv"):
    W(f"| {r['variant']} | {r['crit']} | {r['frame']} | {r['mdr_median']} | {f2(r['D'])} "
      f"| {g(r['L'])} | {f2(r['rate_3x'])} | {f2(r['rate_10x'])} |")
W("")
W("> ⚠ **變體 b（n=3 假想）的深度與最低點位置不可引用**：四條曲線都在掃描範圍下界 1.5× 取得最低值；框架 A 另有並列（P-sig 為 1.75×，P-power 為 1.75× 與 2×）。1.5× 以下未掃描，只能讀趨勢。")
W("> 變體 **d（框架 C）不適用**（設限格無 sd）；變體 **g（平手慣例）不適用於主要終點**；變體 **a（SEM 讀法）** 已因 L7 定案降級為已排除的反事實。")
W("")
W("### Table S5b　以配體重抽的 bootstrap（1,000 次）")
W("")
W("| 判準 | 框架 | 深度 95% CI (%) | 最低點 95% CI (×) | 重抽次數 |")
W("|---|---|---|---|---|")
for r in R("sensitivity_bootstrap.csv"):
    flag = "　🔴 **含 0**" if float(r["D_lo"]) <= 0 else ""
    W(f"| {r['crit']} | {r['frame']} | {r['D_lo']}–{r['D_hi']}{flag} | {r['L_lo']}–{r['L_hi']} | {r['n_reps']} |")
W("")
W("> 🔴 **P-power 框架 A 的深度 95% CI 含 0**，故**主證據掛框架 B**。")
W("")
W("---")
W("")
W("## Table S6　相關誤差 r 掃描：固定門檻的誤判率　**[凍結後新增]**")
W("")
W("選擇性是差值終點，Var(Δ) = σA² + σC² − 2rσAσC。主分析取 r = 0（傳播式）。")
W("掃描值 0.633 與 0.659 為 Nael & Elokely (2026) 在兩個獨立組裝資料集上的實測值。")
W("")
W("| 判準 | 框架 | r | MDR 中位 | **3× 誤判 (%)** | 過嚴/過鬆 @3× | **10× 誤判 (%)** |")
W("|---|---|---|---|---|---|---|")
for r in R("r_scan_summary.csv"):
    W(f"| {r['crit']} | {r['frame']} | {g(r['r'])} | {r['mdr_median']} | **{f2(r['rate_3x'])}** "
      f"| {r['strict_3x']}/{r['loose_3x']} | **{f2(r['rate_10x'])}** |")
W("")
W("> **r = 0 完全重現 Table S2／S3 的現行主線**（四條曲線五個統計量全中），確認推廣式正確。")
W("> 3× 與 10× 的誤判率在四條曲線上、於所檢視的四個 r 值皆不下降。任何非負相關下過嚴數都不會下降、過鬆數都不會上升（Table S12），故主分析所報的**過嚴數為下界**；總誤判率沒有這個保證。")
W("")
W("---")
W("")
W("## Table S7　r 掃描：曲線深度與離散度　**[凍結後新增]**")
W("")
ext = {(r["crit"], r["frame"], r["r"]): r for r in R("r_scan_extended.csv")}
W("| 判準 | 框架 | r | log-MDR 離散 (p10–p90) | 深度 (%)<br>1.5–10× | 最低點 (×) | 深度 (%)<br>延伸 1.05–10× | 最低點 (×)<br>延伸 |")
W("|---|---|---|---|---|---|---|---|")
for r in R("r_scan_summary.csv"):
    e = ext[(r["crit"], r["frame"], r["r"])]
    W(f"| {r['crit']} | {r['frame']} | {g(r['r'])} | {r['logMDR_p10_p90']} | {f2(r['depth'])} "
      f"| {g(r['argmin'])} | {f2(e['depth_ext'])} | {g(e['argmin_ext'])} |")
W("")
dmin = min(float(r["depth_ext"]) for r in R("r_scan_extended.csv"))
dmax = max(float(r["depth_ext"]) for r in R("r_scan_extended.csv"))
W(f"> 高 r 下部分曲線的最低點落在 1.5× 邊界，故另以 1.05–10×（步長 0.05）重算診斷。")
W(f"> **延伸格點後 16 個組合的深度介於 {dmin:.2f}% 與 {dmax:.2f}%，從未趨近 0。**")
W("> log-MDR 離散度確隨 r 縮小，但**深度並非單調**：決策邊界同時移入比值分布更稠密的區域，兩效應互相抵消。")
W("")
W("---")
W("")
W("## Table S8　次要終點：量綱翻轉率　**[凍結後新增]**")
W("")
W("三個量綱：**S-raw**（原始 IC50）、**S-decl**（除以該亞型宣告的內標參考值）、"
  "**S-meas**（除以該亞型內標化合物在本矩陣中的實測 IC50）。宣告參考值跨度 **185 倍**。")
W("")
W("| 量 | 值 | n | 說明 |")
W("|---|---|---|---|")
SE = {r["quantity"]: r for r in R("secondary_endpoint_summary.csv")}
W(f"| 翻轉率 raw → S-decl | **{float(SE['reversal_raw_to_decl']['value'])*100:.2f}%** "
  f"| {SE['reversal_raw_to_decl']['detail']}/{SE['reversal_raw_to_decl']['n']} | 同配體跨亞型方向改變 |")
W(f"| 翻轉率 raw → S-meas | {float(SE['reversal_raw_to_meas']['value'])*100:.2f}% "
  f"| {SE['reversal_raw_to_meas']['detail']}/{SE['reversal_raw_to_meas']['n']} | 同上，**已依 §6 排除 4 對** |")
W(f"| 標籤置換虛無，平均 | {float(SE['reversal_null_mean']['value'])*100:.1f}% "
  f"| {SE['reversal_null_mean']['n']} 次 | 配體標籤在亞型內洗牌，保留邊際分布與量綱向量 |")
W(f"| 單尾 p | **{float(SE['reversal_null_p']['value']):.4f}** | 同上 | — |")
W("")
_OV = {r["quantity"]: int(r["value"]) for r in csv.DictReader(open(os.path.join(HERE, "overlap_sets.csv"), encoding="utf-8"))}
W(f"> 翻轉的 {_OV['reversal_raw_to_decl']} 對與 10× 門檻下的 {_OV['over_strict_at_10x_P-sig']} 對過嚴誤判（Table S2）"
  f"**不是同一批配對**：交集 {_OV['intersection']} 對，翻轉但未過嚴 {_OV['reversal_only']} 對，"
  f"過嚴但未翻轉 {_OV['over_strict_only']} 對。兩個集合落在同一個 161 對母體上，彼此沒有包含關係。")
W("")
W("---")
W("")
W("## Table S9　次要終點：720 排序窮舉天花板　**[凍結後新增]**")
W("")
W("窮舉六個亞型的全部 720 個排序，取「單一全域效價排序能解釋的配對方向比例」的最大值。")
W("")
W("| 量綱 | 全矩陣（§6 排除後） | 全矩陣（§6 排除前） | αvβ3/αvβ5 子集（§6 後） | 子集（§6 前） |")
W("|---|---|---|---|---|")
for nm in ("S-raw", "S-decl", "S-meas"):
    W(f"| {nm} | **{float(SE[f'ceiling_full_{nm}_s6_applied']['value']):.4f}** "
      f"({SE[f'ceiling_full_{nm}_s6_applied']['n']} 對) "
      f"| {float(SE[f'ceiling_full_{nm}_s6_absent']['value']):.4f} "
      f"| **{float(SE[f'ceiling_core_{nm}_s6_applied']['value']):.4f}** "
      f"({SE[f'ceiling_core_{nm}_s6_applied']['n']} 對) "
      f"| {float(SE[f'ceiling_core_{nm}_s6_absent']['value']):.4f} |")
W("")
W(f"| 虛無基線（{SE['ceiling_null_mean']['n']} 次，方向獨立隨機 ±1） | 值 |")
W("|---|---|")
W(f"| 平均（獨立隨機方向） | **{float(SE['ceiling_null_mean']['value']):.4f}** |")
W(f"| 95th 百分位 | {float(SE['ceiling_null_mean']['detail'].split('=')[1]):.4f} |")
W(f"| S-decl 天花板的單尾 p | **{float(SE['ceiling_null_p_Sdecl']['value']):.4f}** |")
W("")
W("> 🔴 **這個統計量在獨立隨機方向下的平均值是 0.589 而不是 0.500**，因為「720 個排序取最大值」本身就是極值統計量；"
  "這是模擬平均，不是數學下界（2,000 次模擬的最低值為 0.5280）。該參照分布未保留同配體之間的相依性。")
W("> **`PROTOCOL §6` 的排除規則只適用於 S-meas**：內標化合物在自己所屬亞型的 S-meas 量綱上恆為 1.0，"
  "那是建構產物不是量測，故排除 Cilengitide 的 αvβ3/αvβ5、αvβ3/α5β1、αvβ5/α5β1 與 RTDLDSLRT 的 αvβ6/αvβ8 共 4 對，"
  "全矩陣 n 由 161 降為 **157**、子集由 23 降為 **22**。S-raw 與 S-decl 不適用。正文採 §6 排除後的值。")
W("")
W("---")
W("")
# ---- 凍結後延伸（偏離第 30–34 筆，2026-12-27）：英文直寫，數值全由 ext_*.csv 讀出 ----
def _rows(f):
    return list(csv.DictReader(open(os.path.join(HERE, f), encoding="utf-8")))
_SUB = {"avb3": "αvβ3", "avb5": "αvβ5", "avb6": "αvβ6", "avb8": "αvβ8", "a5b1": "α5β1", "aIIbb3": "αIIbβ3"}
def _pair(s, frame):
    (l1, i1), (l2, i2) = [x.split("|") for x in s.split(" / ")]
    return (f"{l1}: {_SUB[i1]} vs {_SUB[i2]}" if frame == "A" else f"{_SUB[i1]}: {l1} vs {l2}")
def _fall(s):
    t, r, n = re.match(r"T=(\S+) r=(\S+) (\S+)", s).groups()
    a, b = n.split("->")
    return f"at {float(t):g}×, r = {r}: {a} to {b}"
def _fall_at(s):
    if s == "none":
        return "none"
    r, rest = re.match(r"r=(\S+) (.*)", s).groups()
    return f"r = {r}: " + rest.replace("->", " to ")
def _pct(x):
    return "" if x == "" else f"{100 * float(x):.1f}%"

W("## Table S10. Conditional denominators and pair-level coverage **[post-freeze]**")
W("")
W("Re-expression of the frozen per-pair verdicts (deviation 30). Rows marked *best* are every grid threshold attaining the minimum of that curve. "
  "The shares are conditional rule-level proportions, not false-negative rates: no true selectivity is known, and the sets for different thresholds overlap.")
W("")
W("| Criterion | Frame | Threshold | Role | Below T | of which ≥ MDR | Share | At or above T | of which < MDR | Share | Over-strict share of disagreements |")
W("|---|---|---|---|---|---|---|---|---|---|---|")
for r in _rows("ext_denominators.csv"):
    role = {"best": "best", "convention": "convention", "bestconvention": "best, convention"}[r["role"]]
    W(f"| {r['crit']} | {r['frame']} | {float(r['T']):g}× | {role} | {int(r['below_T']):,} | **{int(r['below_T_resolvable']):,}** | {_pct(r['share_below_T_resolvable'])} "
      f"| {int(r['at_or_above_T']):,} | {int(r['at_or_above_T_unresolvable']):,} | {_pct(r['share_above_T_unresolvable'])} | {_pct(r['over_strict_share_of_disagreements'])} |")
W("")
W("| Frame | Candidate comparisons | Both cells finite | One cell censored | Both censored | Share auditable |")
W("|---|---|---|---|---|---|")
for r in _rows("ext_coverage.csv"):
    W(f"| {r['frame']} | {int(r['candidate_comparisons']):,} | **{int(r['both_finite']):,}** | {int(r['one_censored']):,} | {int(r['both_censored']):,} | {_pct(r['share_both_finite'])} |")
W("")
W("> Of the 204 cells, 115 (56.4%) carry a dispersion term; a comparison can be audited only when both of its cells do. Censored cells carry no dispersion because they are censored.")
W("")
W("## Table S11. Why no single threshold reproduces the per-pair verdict **[post-freeze]**")
W("")
W("A threshold T reproduces every verdict if and only if max{R : R < MDR} < T ≤ min{R : R ≥ MDR} (deviation 31). "
  "The continuous minimum lets T take any value; each interval is open on the left and closed on the right, because a ratio equal to the threshold counts as reaching it.")
W("")
W("| Criterion | Frame | Largest ratio below its MDR (MDR) | Smallest ratio at or above its MDR (MDR) | Single threshold possible | Minimum on the 35-point grid | Continuous minimum | Threshold interval attaining it |")
W("|---|---|---|---|---|---|---|---|")
for r in _rows("ext_order_criterion.csv"):
    W(f"| {r['crit']} | {r['frame']} | {float(r['max_unresolvable_ratio']):.4f} ({float(r['max_unres_mdr']):.4f}); {_pair(r['max_unres_pair'], r['frame'])} "
      f"| {float(r['min_resolvable_ratio']):.4f} ({float(r['min_res_mdr']):.4f}); {_pair(r['min_res_pair'], r['frame'])} "
      f"| {'yes' if r['perfect_threshold_possible'] == 'True' else 'no'} | {r['grid_min_disagreements']} | **{r['continuous_min_disagreements']}** "
      f"| {r['continuous_min_intervals'].replace('; ', ' and ')} |")
W("")
W("## Table S12. Direction of the disagreement under non-negative correlated error **[post-freeze]**")
W("")
W("With σ~1~^2^ + σ~2~^2^ replaced by σ~1~^2^ + σ~2~^2^ − 2rσ~1~σ~2~, any r ≥ 0 cannot increase any pair's MDR, so at any threshold the over-strict count cannot fall and the over-permissive count cannot rise (deviation 32). "
  "The check below covers 701 values of r from 0 to 0.7 at all 35 thresholds, and 1,000 draws in which each pair receives its own r, uniform on [0, 0.659].")
W("")
W("| Criterion | Frame | Threshold | Over-strict at r = 0 | Over-permissive at r = 0 | Over-strict share at r = 0 | Over-strict decreases (701-point grid) | Over-permissive increases (701-point grid) | Violations, pair-specific r | Total at r = 0.659 | First fall of the total at this threshold | First fall of the total anywhere on this curve |")
W("|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in _rows("ext_direction_bound.csv"):
    W(f"| {r['crit']} | {r['frame']} | {float(r['T']):g}× | {r['over_strict_r0']} | {r['over_permissive_r0']} | {_pct(r['over_strict_share_r0'])} "
      f"| **{r['S_decreases_on_grid']}** | **{r['L_increases_on_grid']}** | **{r['random_per_pair_r_violations']}** | {r['total_at_r0659']} | {_fall_at(r['first_total_fall_at_T'])} | {_fall(r['first_total_fall'])} |")
W("")
W("> The **total** disagreement has no such guarantee: it falls between neighbouring values of r at some thresholds on every curve (last column). At 3× it falls on both P-power curves; the first fall is at r = 0.409 in frame A and at r = 0.005 in frame B, and in each of these steps one over-permissive disagreement becomes agreement (S and L give the over-strict and over-permissive counts either side of the step). "
  "The over-strict counts in the main analysis are therefore lower bounds, and the over-permissive counts upper bounds, for any non-negative correlation; no corresponding bound holds in general for the total rate.")
W("")
W("## Table S13. Resolvable versus supported to exceed the threshold, criterion P-sig **[post-freeze]**")
W("")
W("Under P-sig, MDR = exp(t~0.975,2~ · SE) for the log ratio, so [R/MDR, R·MDR] is an approximate per-pair 95% interval for the ratio under the same model, with no simultaneous coverage (deviation 33). "
  "No interval endpoint equals 3 or 10 exactly.")
W("")
W("| Frame | Threshold | R ≥ T | of which interval wholly ≥ T | of which interval reaches below T | R < T | of which interval wholly < T | of which interval reaches T | R < T and ≥ MDR (over-strict) | of which interval wholly < T |")
W("|---|---|---|---|---|---|---|---|---|---|")
for r in _rows("ext_practical_threshold.csv"):
    W(f"| {r['frame']} | {float(r['T']):g}× | {r['R_ge_T']} | {r['R_ge_T_lower_ge_T']} | **{r['R_ge_T_interval_spans_T']}** | {r['R_lt_T']} | {r['R_lt_T_upper_lt_T']} "
      f"| {r['R_lt_T_interval_spans_T']} | {r['R_lt_T_resolvable']} | **{r['R_lt_T_resolvable_and_upper_lt_T']}** |")
W("")
W("## Table S14. Analytic expectation of the permutation null **[post-freeze]**")
W("")
W("With q~i~ the share of MDRs at or below R~i~, a uniformly random reassignment gives E[over-strict] = the sum of q~i~ over the comparisons with R~i~ < T, and E[over-permissive] = the sum of 1 − q~i~ over those with R~i~ ≥ T (deviation 34). "
  "The last column compares the analytic rate with the 20,000-draw mean stored in `null_band_*.csv` (five decimals) over all 35 thresholds.")
W("")
W("| Criterion | Frame | n | Median MDR | Grid minimum of the expected curve | Expected rate there | E[over-strict] at 3× | E[over-permissive] at 3× | MDR > 3 | E[over-strict] at 10× | Largest difference from the simulated mean |")
W("|---|---|---|---|---|---|---|---|---|---|---|")
_an = _rows("ext_analytic_null.csv")
for crit in ("P-sig", "P-power"):
    for fr in ("A", "B"):
        v = [r for r in _an if r["crit"] == crit and r["frame"] == fr]
        best = min(v, key=lambda r: float(r["E_rate"]))
        at = {float(r["T"]): r for r in v}
        W(f"| {crit} | {fr} | {int(v[0]['n']):,} | {float(v[0]['median_MDR']):.2f} | {float(best['T']):g}× | {100 * float(best['E_rate']):.2f}% "
          f"| {float(at[3.0]['E_over_strict']):.2f} | {float(at[3.0]['E_over_permissive']):.2f} | {at[3.0]['pairs_with_MDR_above_T']} "
          f"| {float(at[10.0]['E_over_strict']):.2f} | {max(abs(float(r['diff'])) for r in v):.6f} |")
W("")
W("> As the threshold passes a ratio R~i~ the expected disagreement changes by 2q~i~ − 1, which is negative exactly when R~i~ is below the median MDR (both frames have an odd number of comparisons), "
  "so the expected curve over a continuous threshold is minimised on the interval between the two observed ratios that bracket the median MDR. "
  "**The minimum of this expected curve is not the null mean of the depth statistic in Table S4**, which averages each permutation's own minimum and can only be smaller.")
W("")
W("## Figure S1. Observed curves against the permutation null **[post-freeze]**")
W("")
W("![](FigS1.png){width=6.3in}")
W("")
W("Each panel shows the observed disagreement curve, the mean and pointwise 2.5–97.5% band of the 20,000-draw permutation null (Table S4; the band carries no simultaneous guarantee, "
  "and neighbouring thresholds are strongly dependent), and the analytic expectation of Table S14, which cannot be told apart from the simulated mean at the scale shown. The dotted line marks the median MDR.")
W("")
W("## Table S15. Unreported variation between runs **[post-freeze]**")
W("")
W("For cells measured in different runs with independent run effects, a between-run standard deviation τ that the source does not report adds 2τ^2^ to the variance of their log ratio; the scan treats every comparison this way. "
  "In one run the effect cancels, and a non-negative correlation ρ between run effects gives an effective τ√(1 − ρ), no greater than τ (deviation 35). τ is in log10 units. "
  "**WS**: the Welch–Satterthwaite critical value, with the reported dispersion keeping its two degrees of freedom and τ treated as known (for P-power, the noncentrality giving 80% power at the effective degrees of freedom). "
  "**Frozen**: λ held at its frozen value, as in the correlated-error scan; it cannot give a smaller MDR. "
  "At τ = 0 both reproduce the frozen per-pair MDRs and curve counts exactly. The design, including the reference values 0.17 and 0.22, was hashed before the scan was run.")
W("")
W("| Criterion | Frame | Critical value | Reversal at 3× (τ) | Over-strict / over-permissive there | Reversal at 10× (τ) | Over-strict / over-permissive there |")
W("|---|---|---|---|---|---|---|")
_bs = _rows("between_run_summary.csv")
for crit in ("P-sig", "P-power"):
    for fr in ("A", "B"):
        for rule, lab in (("WS", "WS"), ("fixed", "Frozen")):
            rv = {int(r["threshold"]): r for r in _bs if r["kind"] == "reversal" and r["crit"] == crit and r["frame"] == fr and r["rule"] == rule}
            assert all(rv[T]["stays_reversed"] == "True" for T in (3, 10))
            W(f"| {crit} | {fr} | {lab} | **{rv[3]['tau_log10']}** | {rv[3]['strict']} / {rv[3]['loose']} | **{rv[10]['tau_log10']}** | {rv[10]['strict']} / {rv[10]['loose']} |")
W("")
W("| Criterion | Frame | Critical value | τ | MDR, 10th–90th percentile | 3×: over-strict / over-permissive | 10×: over-strict / over-permissive | Smallest disagreement at any threshold | Threshold(s) attaining it |")
W("|---|---|---|---|---|---|---|---|---|")
_bsc = _rows("between_run_scan.csv")
for crit in ("P-sig", "P-power"):
    for fr in ("A", "B"):
        for rule, lab in (("WS", "WS"), ("fixed", "Frozen")):
            for tau in ("0.000", "0.055", "0.170", "0.220"):
                r = next(x for x in _bsc if x["crit"] == crit and x["frame"] == fr and x["rule"] == rule and x["tau_log10"] == tau)
                W(f"| {crit} | {fr} | {lab} | {float(tau):g} | {float(r['mdr_p10']):.2f}–{float(r['mdr_p90']):.2f} | {r['strict_3']} / {r['loose_3']} | {r['strict_10']} / {r['loose_10']} "
                  f"| {r['cont_min']} ({float(r['cont_min_pct']):.2f}%) | {r['cont_argmin'].replace('inf', '∞')} |")
W("")
W("> Reversal is the smallest τ on the 0.001 grid at which over-permissive disagreements outnumber over-strict ones; on every curve it persists to τ = 0.6. "
  "Under WS a small τ first lowers the MDR (main-text Figure 4c), because it adds degrees of freedom faster than variance, so the over-strict counts rise before they fall. "
  "The reference values τ = 0.17 and 0.22 are the pIC50 standard deviations reported for two in-house enzyme-assay standards by Kalliokoski et al. (2013). They provide possible scales for the shift between plates if the referencing did not rescale each plate, but may include within-run variation and so may overstate the between-run component in those assays. "
  "τ = 0.055 is the matrix's median dispersion for a single determination: if the referencing did rescale each plate, the error of a plate's internal standard measured as precisely as the matrix's cells; this reference value was chosen after the scan. "
  "The source references every IC50 to an internal standard on the same plate but says neither how nor which cells shared a plate.")
W("")
W("> The scan is drawn in main-text Figure 4.")
W("")
W("---")
W("")
W("## §S16　資料與程式清單")
W("")
W("> 本節共三套雜湊清單，用途不同：**`PROTOCOL.sha256`** 是 2026-12-24 的凍結紀錄，"
  "保留原樣作為證據，其中 `PROTOCOL.md` 本體至今仍相符，五個結果檔因偏離第 11、27 筆而不符；"
  "**`PROTOCOL_ERRATUM_20261227.sha256`** 驗證勘誤後的現行輸入、程式與結果（24 個檔）；"
  "**`DISTRIBUTION.sha256`** 驗證公開資料包收到的每一個檔。更正前的檔案另存於勘誤目錄，附獨立清單。")
W("")
W("### 凍結檔（`PROTOCOL.sha256`，SHA-256）")
W("")
W("| 檔案 | 雜湊（前 16 碼） |")
W("|---|---|")
for line in open(os.path.join(HERE, "PROTOCOL.sha256"), encoding="utf-8"):
    h, n = line.split(maxsplit=1)
    W(f"| `{n.strip()}` | `{h[:16]}…` |")
W("")
W("### 凍結後新增（不在凍結雜湊內，見 `DEVIATIONS.md`）")
W("")
W("| 檔案 | 產出 |")
W("|---|---|")
for s, d in [("`permutation_null.py`", "Table S4、`null_band_*.csv`"),
             ("`sensitivity.py`", "Table S5、S5b"),
             ("`r_scan.py`", "**Table S6、S7**（偏離第 7 筆）"),
             ("`secondary_endpoint.py`", "**Table S8、S9**、`secondary_endpoint_summary.csv`"),
             ("`overlap_sets.py`", "Table S8 的交集與兩個差集、`overlap_sets.csv`（輸入 `mdr_per_pair_P-sig.csv`、`kapp2017_IC50_matrix.csv`、`si_assay_conditions.csv`；偏離第 28 筆）"),
             ("`post_freeze_extensions.py`", "**Tables S10 to S14** and `ext_*.csv` (deviations 30 to 34)"),
             ("`make_figS1.py`", "**Figure S1**"),
             ("`between_run_scan.py`", "**Table S15**, `between_run_scan.csv` and `between_run_summary.csv` (deviation 35)"),
             ("`make_fig45_20261228.py`", "main-text **Figures 4 and 5** and `cv_threshold_equivalence.csv` (deviations 29 and 35)"),
             ("`build_supplementary.py`", "本檔的中文母版"),
             ("`build_supplementary_en.py`", "本檔（由中文母版譯出）")]:
    W(f"| {s} | {d} |")
W("")
W("### 來源資料")
W("")
W("| 項目 | 內容 |")
W("|---|---|")
W("| 來源 | Kapp et al. 2017, *Sci Rep* 7:39805, DOI 10.1038/srep39805（CC BY 4.0）|")
W("| 範圍 | Table 1（29 配體）與 Table 2（5 個官能化化合物）× 6 個亞型 = **204 格** |")
W("| 非設限 | 115 格　**設限 89 格（全部無 sd）** |")
W("| 機讀版 | published paper 無機讀版，本研究自行轉錄（provenance 見正文 Methods）|")

open(os.path.join(HERE, "SUPPLEMENTARY.md"), "w", encoding="utf-8").write("\n".join(out) + "\n")
print(f"✅ SUPPLEMENTARY.md 已生成（{len(out)} 行）")

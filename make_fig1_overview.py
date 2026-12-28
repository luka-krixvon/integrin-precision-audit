#!/usr/bin/env python3
"""Figure 1 — OVERVIEW：一眼看完整篇。上排：矩陣 → 一個差異 → 兩種判決；下排：同一個問題問遍全部同配體配對。
下排用方格圖，一格是一對比較；散佈圖與門檻曲線只放在 Figure 3，兩張圖不重複（2026-12-27 重排）。
每一格都由凍結結果檔算出，不手打數字；字級以 6.3 英寸原寸計。"""
import csv, os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
R = lambda f: list(csv.DictReader(open(os.path.join(HERE, f), encoding="utf-8")))
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica"],
                     "svg.fonttype": "none", "pdf.fonttype": 42, "axes.linewidth": .8})
INK, GREY, FAINT = "#111827", "#9ca3af", "#e5e7eb"
DISCARD, KEEP = "#c2410c", "#0e7490"

rows = [r for r in csv.DictReader([l for l in open(SRC, encoding="utf-8") if not l.startswith("#")])]
LIG = sorted({r["ligand"] for r in rows}); SUB = ["avb3", "avb5", "avb6", "avb8", "a5b1", "aIIbb3"]
G = np.full((len(LIG), 6), np.nan); CEN = np.zeros_like(G, bool)
for r in rows:
    i, j = LIG.index(r["ligand"]), SUB.index(r["integrin"])
    if r["censored"] == "1": CEN[i, j] = True
    else: G[i, j] = np.log10(float(r["ic50_nM"]))
n_val, n_cen = int(np.isfinite(G).sum()), int(CEN.sum())
assert G.shape == (34, 6) and n_val + n_cen == 204
cells = {(r["ligand"], r["integrin"]): (float(r["ic50_nM"]), float(r["sd_nM"]))
         for r in rows if r["censored"] == "0" and r["sd_nM"].strip() not in ("", "NA", "nan")}
PP = R("mdr_per_pair_P-sig.csv")
EX = "c(RGDyK)"; (i1, s1), (i2, s2) = cells[(EX, "a5b1")], cells[(EX, "avb6")]
ex_r = max(i1, i2) / min(i1, i2)
ex_m = float(next(r["mdr"] for r in PP if r["a"].startswith(EX + "|a5b1") and r["b"].startswith(EX + "|avb6")))
assert ex_m < ex_r < 3
# 下排：固定倍率判成「不選擇」的同配體配對裡，有幾對其實分辨得出來（與 ext_denominators.csv、曲線檔互相核對）
CV = {float(r["threshold"]): r for r in R("mdr_curve_P-sig.csv")}
PA = [(float(r["ratio"]), float(r["mdr"])) for r in PP if r["frame"] == "A"]; assert len(PA) == 161
WAF = {}
for t in (3, 10):
    below = [(q, m) for q, m in PA if q < t]; res = sum(q >= m for q, m in below)
    assert res == int(CV[float(t)]["A_strict"]), (t, res)
    WAF[t] = (res, len(below))
# 圖底那句話的依據：兩個框架在 3× 與 10× 的不一致幾乎全是過嚴（R≥MDR 只表示能與 1 區分，不寫成 real）
share = {(t, f): int(CV[t][f + "_strict"]) / (int(CV[t][f + "_strict"]) + int(CV[t][f + "_loose"]))
         for t in (3.0, 10.0) for f in "AB"}
assert min(share.values()) > .99, share

FW, FH = 6.3, 5.02                                  # 英寸；投稿檔以 6.3 英寸原寸置入
fig = plt.figure(figsize=(FW, FH)); fig.patch.set_facecolor("white")
Y0, H = 3.05, 1.55                                  # 上排三格共用的底邊與高度（英寸）
BOX = [(.12, 1.40), (2.08, 1.45), (4.05, 2.12)]     # 每格的左緣與寬度（英寸）
axes = [fig.add_axes([x / FW, Y0 / FH, w / FW, H / FH]) for x, w in BOX]

def title(x, y, letter, text):
    fig.text(x / FW, y / FH, letter, ha="left", va="top", fontsize=11.5, weight="bold", color=INK)
    fig.text((x + .20) / FW, y / FH, text, ha="left", va="top", fontsize=11, weight="bold", color=INK)
def under(k, text, dy=0, c="#374151", w="normal"):
    fig.text((BOX[k][0] + BOX[k][1] / 2) / FW, (Y0 - .33 - dy) / FH, text, ha="center", va="top",
             fontsize=9.5, color=c, weight=w)
def arrow(p, q):
    fig.add_artist(FancyArrowPatch((p[0] / FW, p[1] / FH), (q[0] / FW, q[1] / FH), arrowstyle="-|>",
                                   mutation_scale=14, lw=1.5, color=GREY, shrinkA=0, shrinkB=0))
TOP = FH - .07

# ---- a. 真實矩陣 ----
ax = axes[0]
ax.imshow(np.ma.masked_invalid(G), aspect="auto", cmap="YlGnBu", interpolation="nearest")
yy, xx = np.where(CEN); ax.scatter(xx, yy, s=2.6, color="#b91c1c", lw=0)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values(): sp.set_edgecolor(GREY); sp.set_linewidth(.8)
title(BOX[0][0], TOP, "a", "Published matrix"); under(0, "34 ligands × 6 subtypes", .0)

# ---- b. 真實一對 ----
arrow((1.62, Y0 + H / 2), (1.98, Y0 + H / 2)); ax = axes[1]
ax.errorbar([0, 1], [i1, i2], yerr=[s1, s2], fmt="o", ms=7, mfc="white", mew=1.7, color=INK,
            ecolor=INK, elinewidth=1.5, capsize=4.5, capthick=1.5)
ax.set_yscale("log"); ax.set_ylim(46, 420); ax.set_xlim(-.62, 1.62)
ax.set_xticks([0, 1]); ax.set_xticklabels(["α5β1", "αvβ6"], fontsize=9.5)
ax.set_yticks([]); ax.minorticks_off()
ax.text(0, (i1 + s1) * 1.09, f"{i1:g} ± {s1:g} nM", ha="center", va="bottom", fontsize=9, color=INK)
ax.text(1, (i2 - s2) / 1.10, f"{i2:g} ± {s2:g} nM", ha="center", va="top", fontsize=9, color=INK)
ax.plot([1, 1], [(i2 + s2) * 1.12, i1], color=GREY, lw=1.1); ax.plot([.88, 1.12], [i1, i1], color=GREY, lw=1.1)
ax.text(.90, (i1 * i2) ** .5, f"{ex_r:.2f}×", ha="right", va="center", fontsize=12, weight="bold", color=INK)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.tick_params(length=3, width=.8)
title(BOX[1][0], TOP, "b", "One difference"); under(1, f"one ligand, {EX}")

# ---- c. 兩種判決 ----
arrow((3.62, Y0 + H / 2), (3.94, Y0 + H / 2)); ax = axes[2]
ax.set_xscale("log"); ax.set_xlim(1, 4); ax.set_ylim(0, 1)
ax.axvspan(1, ex_m, color=FAINT, lw=0); ax.axvspan(ex_m, 3, color=DISCARD, alpha=.18, lw=0)
ax.axvline(ex_m, ymax=.80, color=KEEP, lw=2); ax.axvline(3, ymax=.80, color=DISCARD, lw=2, ls="--")
for q in ax.patches: q.set_height(.80) if hasattr(q, "set_height") else None
ax.plot([ex_r], [.24], "o", ms=9, color=INK, zorder=4)
ax.text(ex_r / 1.08, .24, f"{ex_r:.2f}×", ha="right", va="center", fontsize=10, weight="bold", color=INK)
ax.text(ex_m, .82, f"resolves\n{ex_m:.2f}×", fontsize=9, color=KEEP, ha="center", va="bottom", linespacing=1.1)
ax.text(3, .82, "3-fold\nrule", fontsize=9, color=DISCARD, ha="center", va="bottom", linespacing=1.1)
ax.text(ex_m ** .5, .56, "not\nresolvable", fontsize=9, color="#4b5563", ha="center", va="center", linespacing=1.1)
ax.text((ex_m * 3) ** .5, .56, "resolvable,\nbelow 3×", fontsize=9, color=DISCARD, ha="center", va="center",
        weight="bold", linespacing=1.1)
ax.set_yticks([]); ax.set_xticks([1, 2, 3, 4]); ax.set_xticklabels(["1×", "2×", "3×", "4×"], fontsize=9.5)
ax.minorticks_off()
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.tick_params(length=3, width=.8)
title(BOX[2][0], TOP, "c", "Two verdicts")
under(2, "3-fold rule: not selective", 0, DISCARD, "bold"); under(2, "its own precision: resolvable", .18, KEEP, "bold")

# ---- d. 同一個問題問遍全部同配體配對 ----
arrow((BOX[2][0] + BOX[2][1] / 2, 2.30), (BOX[2][0] + BOX[2][1] / 2, 2.06))
title(.12, 2.27, "d", "Same-ligand pairs the rule rejects")
fig.text(.32 / FW, 2.05 / FH, "One square is one same-ligand pair the rule calls not selective", ha="left", va="top",
         fontsize=9.5, color="#374151")
P, S, ROWS, YB = .182, .150, 6, .62
bg = fig.add_axes([0, 0, 1, 1], zorder=-1); bg.set_xlim(0, FW); bg.set_ylim(0, FH); bg.axis("off")
def waffle(x, t):
    k, n = WAF[t]
    fig.text(x / FW, (YB + ROWS * P - .02) / FH, f"{t}-fold rule", fontsize=10, color=INK, ha="left", va="top")
    fig.text(x / FW, (YB + .50) / FH, str(k), fontsize=25, weight="bold", color=DISCARD, ha="left", va="center")
    fig.text(x / FW, (YB + .10) / FH, f"of {n}", fontsize=11, color=INK, ha="left", va="center")
    for i in range(n):
        bg.add_patch(Rectangle((x + .86 + (i // ROWS) * P, YB + (ROWS - 1 - i % ROWS) * P), S, S,
                               fc=DISCARD if i < k else "#cbd5e1", lw=0))
waffle(.32, 3); waffle(2.80, 10)
bg.add_patch(Rectangle((.32, .385), .12, .12, fc=DISCARD, lw=0)); bg.add_patch(Rectangle((3.10, .385), .12, .12, fc="#cbd5e1", lw=0))
fig.text(.50 / FW, .445 / FH, "resolvable on the source's own precision", fontsize=9.5, va="center", color=INK)
fig.text(3.28 / FW, .445 / FH, "not resolvable", fontsize=9.5, va="center", color=INK)
fig.text(.5, .06 / FH, "At 3× and 10×, almost every disagreement is a resolvable difference called not selective.",
         ha="center", va="bottom", fontsize=10.0, color=INK, weight="bold")
for e in ("svg", "pdf", "png"):
    fig.savefig(os.path.join(HERE, f"Figure1_overview.{e}"), dpi=600, facecolor="white")
plt.close(fig)
print(f"✅ Figure 1 overview　{EX} {ex_r:.2f}× vs MDR {ex_m:.2f}×　3×：{WAF[3]}　10×：{WAF[10]}　過嚴占不一致的最低比例 {min(share.values()):.4f}")

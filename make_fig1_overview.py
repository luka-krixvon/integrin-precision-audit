#!/usr/bin/env python3
"""Figure 1 — OVERVIEW：整篇研究的敘事圖，左到右一條線。
圖像為主、文字極少。每個小圖都是真實資料繪的，不是示意。"""
import csv, os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
R = lambda f: list(csv.DictReader(open(os.path.join(HERE, f), encoding="utf-8")))
mpl.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial"],
                     "svg.fonttype": "none", "pdf.fonttype": 42, "axes.linewidth": .6})
INK, GREY, FAINT = "#111827", "#9ca3af", "#eef0f3"
DISCARD, KEEP = "#c2410c", "#0e7490"

rows = [r for r in csv.DictReader([l for l in open(SRC, encoding="utf-8") if not l.startswith("#")])]
LIG = sorted({r["ligand"] for r in rows}); SUB = ["avb3", "avb5", "avb6", "avb8", "a5b1", "aIIbb3"]
G = np.full((len(LIG), 6), np.nan); CEN = np.zeros_like(G, bool)
for r in rows:
    i, j = LIG.index(r["ligand"]), SUB.index(r["integrin"])
    if r["censored"] == "1": CEN[i, j] = True
    else: G[i, j] = np.log10(float(r["ic50_nM"]))
cells = {(r["ligand"], r["integrin"]): (float(r["ic50_nM"]), float(r["sd_nM"]))
         for r in rows if r["censored"] == "0" and r["sd_nM"].strip() not in ("", "NA", "nan")}
PP = R("mdr_per_pair_P-sig.csv")
A = [(float(r["ratio"]), float(r["mdr"])) for r in PP if r["frame"] == "A"]
CVr = R("mdr_curve_P-sig.csv")
T = np.array([float(r["threshold"]) for r in CVr])
rA = np.array([(int(r["A_strict"]) + int(r["A_loose"])) / int(r["A_n"]) * 100 for r in CVr])
rB = np.array([(int(r["B_strict"]) + int(r["B_loose"])) / int(r["B_n"]) * 100 for r in CVr])
EX = "c(RGDyK)"; (i1, s1), (i2, s2) = cells[(EX, "a5b1")], cells[(EX, "avb6")]
ex_r = max(i1, i2) / min(i1, i2)
ex_m = float(next(r["mdr"] for r in PP if r["a"].startswith(EX + "|a5b1") and r["b"].startswith(EX + "|avb6")))
n_os3 = int(CVr[6]["A_strict"]); n_os10 = int(CVr[34]["A_strict"])

fig = plt.figure(figsize=(7.2, 2.95))
fig.patch.set_facecolor("white")
Y0, H = .30, .50                      # 五個小圖共用的垂直位置
W = .139                              # 小圖寬
XS = [.045, .237, .429, .621, .813]   # 五站起點
TITLES = ["A published matrix", "One difference", "Can it be resolved?",
          "All 161 same-ligand pairs", "35 thresholds"]

def cap(x, t, sub, c=INK):
    fig.text(x + W/2, Y0 + H + .105, t, ha="center", va="bottom", fontsize=7.6,
             weight="bold", color=INK)
    fig.text(x + W/2, Y0 - .115, sub, ha="center", va="top", fontsize=6.5,
             color="#4b5563", linespacing=1.4)

def spine(x1, x2, c=GREY):
    fig.add_artist(FancyArrowPatch((x1, Y0 + H/2), (x2, Y0 + H/2), arrowstyle="-|>",
                                   mutation_scale=9, lw=.9, color=c, shrinkA=0, shrinkB=0))

# ---- 1. 真實矩陣縮圖 ----
ax = fig.add_axes([XS[0], Y0, W, H])
ax.imshow(np.ma.masked_invalid(G), aspect="auto", cmap="YlGnBu", interpolation="nearest")
yy, xx = np.where(CEN); ax.scatter(xx, yy, s=.9, color="#b91c1c", lw=0)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values(): sp.set_edgecolor(GREY); sp.set_linewidth(.6)
cap(XS[0], TITLES[0], "34 ligands × 6 subtypes\n115 values · 89 censored (red)")

# ---- 2. 真實一對 ----
spine(XS[0] + W + .012, XS[1] - .012)
ax = fig.add_axes([XS[1], Y0, W, H])
ax.errorbar([0, 1], [i1, i2], yerr=[s1, s2], fmt="o", ms=4.5, mfc="white", mew=1.2,
            color=INK, ecolor=INK, elinewidth=1, capsize=2.6, capthick=1)
ax.set_yscale("log"); ax.set_ylim(50, 400); ax.set_xlim(-.5, 1.5)
ax.set_xticks([0, 1]); ax.set_xticklabels([r"$\alpha$5$\beta$1", r"$\alpha$v$\beta$6"], fontsize=6.2)
ax.set_yticks([]); ax.minorticks_off()
ax.text(.5, 330, f"{ex_r:.2f}×", ha="center", fontsize=7.6, weight="bold", color=INK)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.tick_params(length=2, width=.6)
cap(XS[1], TITLES[1], f"{EX}\n2.74× — below the 3-fold rule,\nso: not selective")

# ---- 3. 裁決落點 ----
spine(XS[1] + W + .012, XS[2] - .012)
ax = fig.add_axes([XS[2], Y0, W, H])
ax.set_xscale("log"); ax.set_xlim(1, 5); ax.set_ylim(0, 1)
ax.axvspan(1, ex_m, color=FAINT, lw=0); ax.axvspan(ex_m, 3, color=DISCARD, alpha=.18, lw=0)
ax.axvline(ex_m, color=KEEP, lw=1.1); ax.axvline(3, color=DISCARD, lw=1.1, ls="--")
ax.plot([ex_r], [.5], "o", ms=5.5, color=INK, clip_on=False)
ax.text(ex_m, 1.04, f"MDR\n{ex_m:.2f}×", fontsize=5.9, color=KEEP, ha="center", va="bottom",
        linespacing=1.25)
ax.text(3, 1.04, "3-fold\nrule", fontsize=5.9, color=DISCARD, ha="center", va="bottom",
        linespacing=1.25)
ax.set_yticks([]); ax.set_xticks([1, 2, 3, 5])
ax.set_xticklabels(["1×", "2×", "3×", "5×"], fontsize=6.2); ax.minorticks_off()
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.tick_params(length=2, width=.6)
cap(XS[2], TITLES[2], f"yes — these two cells resolve\n{ex_m:.2f}×. So it is resolvable,\nyet labelled not selective.", DISCARD)

# ---- 4. 全矩陣散佈 ----
spine(XS[2] + W + .012, XS[3] - .012)
ax = fig.add_axes([XS[3], Y0, W, H])
ax.fill_between([1, 3], [1, 3], [3, 3], color=DISCARD, alpha=.20, lw=0, zorder=0)
ax.plot([1, 3], [1, 3], color=DISCARD, lw=1.0, zorder=4)
ax.plot([1, 3], [3, 3], color=DISCARD, lw=1.0, zorder=4)
ax.scatter([a[1] for a in A], [a[0] for a in A], s=4.5, facecolor="none",
           edgecolor="#1e3a8a", lw=.5, zorder=3)
ax.plot([3, 1e3], [3, 1e3], color=INK, lw=.7, zorder=2)
ax.axhline(3, color=DISCARD, lw=.8, ls="--", zorder=2, xmin=.42)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1.1, 8); ax.set_ylim(.9, 600)
ax.set_xticks([2, 4, 8]); ax.set_xticklabels(["2×", "4×", "8×"], fontsize=6.2)
ax.set_yticks([1, 10, 100]); ax.set_yticklabels(["1×", "10×", "100×"], fontsize=6.2)
ax.minorticks_off(); ax.tick_params(length=2, width=.6)
ax.set_xlabel("MDR of that pair", fontsize=6.2, labelpad=1.5)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
cap(XS[3], TITLES[3], f"outlined wedge: above the\ndiagonal, below 3× —\nresolvable, labelled\nnot selective ({n_os3}/161)", DISCARD)

# ---- 5. 曲線 ----
spine(XS[3] + W + .012, XS[4] - .012)
ax = fig.add_axes([XS[4], Y0, W, H])
ax.plot(T, rB, color="#9f1239", lw=1.3); ax.plot(T, rA, color="#1e3a8a", lw=1.3)
ax.text(T[-1], rB[-1], " B", color="#9f1239", fontsize=6.2, va="center", weight="bold")
ax.text(T[-1], rA[-1], " A", color="#1e3a8a", fontsize=6.2, va="center", weight="bold")
for x, st in ((3, "--"), (10, ":")): ax.axvline(x, color=DISCARD, lw=.8, ls=st)
ax.set_xlim(1.5, 10); ax.set_ylim(0, 45)
ax.set_xticks([2, 5, 10]); ax.set_xticklabels(["2×", "5×", "10×"], fontsize=6.2)
ax.set_yticks([0, 20, 40]); ax.set_yticklabels(["0", "20", "40%"], fontsize=6.2)
ax.tick_params(length=2, width=.6)
ax.set_xlabel("threshold", fontsize=6.2, labelpad=1.5)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
cap(XS[4], TITLES[4], f"best of 35 still {rA[int(np.argmin(rA))]:.2f}% off;\nat 10× it is {rA[34]:.0f}%, of which\nall {n_os10} are over-strict", DISCARD)

fig.add_artist(Rectangle((.045, .035), .907, .001, color="#d1d5db", lw=0))
fig.text(.5, -.035, "At the 3× and 10× conventions, nearly every disagreement is a resolvable difference called not selective.",
         ha="center", fontsize=8.2, color=INK, weight="bold")
for e in ("svg", "pdf", "png"):
    fig.savefig(os.path.join(HERE, f"Figure1_overview.{e}"), bbox_inches="tight", dpi=600,
                facecolor="white")
plt.close(fig)
print(f"✅ Figure 1 overview　5 站　3× 過嚴 {n_os3}／10× {n_os10}　最低 {rA.min():.2f}%")

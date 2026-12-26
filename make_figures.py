#!/usr/bin/env python3
"""Figure 1（總覽）／Figure 2（方法）—— v2，資料導向重做。
🔒 數值全綁凍結 CSV 與原始矩陣，無手打。輸出 SVG／PDF／PNG。"""
import csv, os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
R = lambda f: list(csv.DictReader(open(os.path.join(HERE, f), encoding="utf-8")))

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial"],
    "font.size": 7, "axes.linewidth": .6,
    "xtick.major.width": .6, "ytick.major.width": .6,
    "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "xtick.minor.size": 1.4, "ytick.minor.size": 1.4,
    "xtick.labelsize": 6.6, "ytick.labelsize": 6.6, "axes.labelsize": 7.4,
    "axes.labelpad": 2.6, "legend.handlelength": 1.3, "legend.handletextpad": .55,
    "svg.fonttype": "none", "pdf.fonttype": 42,
})
INK, GREY, FAINT = "#111827", "#9ca3af", "#e5e7eb"
DISCARD, ADMIT = "#c2410c", "#0e7490"        # 丟掉訊號 / 放行雜訊
FA, FB = "#1e3a8a", "#9f1239"

def letter(ax, s, dx=-.155, dy=1.10):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.5, weight="bold", va="top", ha="left")
def tidy(ax):
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)

# ---------------- 資料 ----------------
rows = [r for r in csv.DictReader([l for l in open(SRC, encoding="utf-8") if not l.startswith("#")])]
cells = {(r["ligand"], r["integrin"]): (float(r["ic50_nM"]), float(r["sd_nM"]))
         for r in rows if r["censored"] == "0" and r["sd_nM"].strip() not in ("", "NA", "nan")}
PP = R("mdr_per_pair_P-sig.csv")
A = [(float(r["ratio"]), float(r["mdr"])) for r in PP if r["frame"] == "A"]
B = [(float(r["ratio"]), float(r["mdr"])) for r in PP if r["frame"] == "B"]
CV = R("mdr_curve_P-sig.csv")
T = np.array([float(r["threshold"]) for r in CV])
rate = lambda F: np.array([(int(r[f"{F}_strict"]) + int(r[f"{F}_loose"])) / int(r[f"{F}_n"]) * 100 for r in CV])
frac = lambda F, k: np.array([int(r[f"{F}_{k}"]) / int(r[f"{F}_n"]) * 100 for r in CV])
rateA, rateB = rate("A"), rate("B")
EX = "c(RGDyK)"
(i1, s1), (i2, s2) = cells[(EX, "a5b1")], cells[(EX, "avb6")]
ex_r = max(i1, i2) / min(i1, i2)
ex_m = float(next(r["mdr"] for r in PP if r["a"].startswith(EX + "|a5b1") and r["b"].startswith(EX + "|avb6")))

# ================= FIGURE 3（Results 資料圖）=================
fig = plt.figure(figsize=(7.1, 5.3))
gs = fig.add_gridspec(2, 2, hspace=.60, wspace=.40,
                      left=.085, right=.975, top=.90, bottom=.095)

# ---- (a) 一個真實配對：量到的兩個值 ----
ax = fig.add_subplot(gs[0, 0]); letter(ax, "a", -.26)
ax.set_title(f"One pair from the matrix: {EX}", fontsize=7.6, loc="left", pad=6, color=INK)
xs = [0, 1]
ax.errorbar(xs, [i1, i2], yerr=[s1, s2], fmt="o", ms=5, mfc="white", mew=1.3,
            color=INK, ecolor=INK, elinewidth=1.1, capsize=3, capthick=1.1, zorder=3)
ax.set_yscale("log"); ax.set_xlim(-.55, 1.85); ax.set_ylim(45, 420)
ax.set_xticks(xs); ax.set_xticklabels([r"$\alpha$5$\beta$1", r"$\alpha$v$\beta$6"])
ax.set_ylabel("IC$_{50}$  (nM)")
ax.set_yticks([50, 100, 200, 400]); ax.set_yticklabels(["50", "100", "200", "400"])
ax.minorticks_off()
for x, v, sd in zip(xs, [i1, i2], [s1, s2]):
    ax.text(x + .09, v, f"{v:g} ± {sd:g}", fontsize=6.4, va="center", color=INK)
ax.plot([1.52, 1.52], [i2, i1], color=GREY, lw=.9)
for y in (i1, i2): ax.plot([1.46, 1.58], [y, y], color=GREY, lw=.9)
ax.text(1.65, (i1 * i2) ** .5, f"{ex_r:.2f}×", fontsize=7.2, va="center", color=INK, weight="bold")
tidy(ax)

# ---- (b) 這一對的裁決落在哪 ----
ax = fig.add_subplot(gs[0, 1]); letter(ax, "b", -.20)
ax.set_title("Where that difference falls", fontsize=7.6, loc="left", pad=6, color=INK)
ax.set_xscale("log"); ax.set_xlim(1, 6); ax.set_ylim(0, 1)
ax.axvspan(1, ex_m, color=FAINT, lw=0)
ax.axvspan(ex_m, 3, color=DISCARD, alpha=.17, lw=0)
for x, lab, c in ((ex_m, f"MDR {ex_m:.2f}×", ADMIT), (3, "3-fold rule", DISCARD)):
    ax.axvline(x, color=c, lw=1.1, ls="--" if x == 3 else "-")
    ax.text(x, .985, lab, fontsize=6.6, color=c, ha="center", va="top",
            bbox=dict(facecolor="white", edgecolor="none", alpha=.82, pad=1.2))
ax.plot([ex_r], [.46], "o", ms=6.5, color=INK, zorder=4, clip_on=False)
ax.text(ex_r, .30, f"observed\n{ex_r:.2f}×", fontsize=6.6, ha="center", va="top", color=INK,
        bbox=dict(facecolor="white", edgecolor="none", alpha=.82, pad=1.2))
ax.text((1 * ex_m) ** .5, .80, "not resolvable\nby these two cells", fontsize=6.2,
        ha="center", va="center", color="#6b7280")
ax.text((ex_m * 3) ** .5, .80, "resolvable,\nbut discarded", fontsize=6.2,
        ha="center", va="center", color=DISCARD, weight="bold")
ax.set_yticks([]); ax.set_xticks([1, 2, 3, 4, 6])
ax.set_xticklabels(["1×", "2×", "3×", "4×", "6×"]); ax.minorticks_off()
ax.set_xlabel("fold difference")
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)

# ---- (c) 全矩陣：每一對的比值 vs 它自己的 MDR ----
ax = fig.add_subplot(gs[1, 0]); letter(ax, "c", -.26)
ax.set_title("Every pair, against its own resolving power", fontsize=7.6, loc="left", pad=6, color=INK)
lo, hi = .9, 2e3
ax.fill_between([1, 3], [1, 3], [3, 3], color=DISCARD, alpha=.13, lw=0, zorder=0)
ax.plot([lo, hi], [lo, hi], color=INK, lw=.8, zorder=2)
bx, by = np.array([b[1] for b in B]), np.array([b[0] for b in B])
axr, aym = np.array([a[1] for a in A]), np.array([a[0] for a in A])
ax.scatter(bx, by, s=2.2, color=FB, alpha=.22, lw=0, zorder=1)
ax.scatter(axr, aym, s=9, facecolor="none", edgecolor=FA, lw=.65, zorder=3)
ax.plot([ex_m], [ex_r], "o", ms=5, color=INK, zorder=5)
ax.axhline(3, color=DISCARD, lw=.9, ls="--", zorder=2)
ax.axhline(10, color=DISCARD, lw=.9, ls=":", zorder=2)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1.05, 9); ax.set_ylim(.9, 1.2e3)
ax.set_xlabel("minimum detectable ratio of that pair")
ax.set_ylabel("observed fold difference")
ax.set_xticks([1.5, 2, 3, 5, 8]); ax.set_xticklabels(["1.5×", "2×", "3×", "5×", "8×"])
ax.set_yticks([1, 10, 100, 1000]); ax.set_yticklabels(["1×", "10×", "100×", "1000×"])
ax.minorticks_off()
ax.text(1.12, 3.9, "3-fold", fontsize=6.3, color=DISCARD)
ax.text(1.12, 13, "10-fold", fontsize=6.3, color=DISCARD)
ax.text(2.45, 1.32, "resolvable,\ndiscarded at 3×", fontsize=6.3, color=DISCARD,
        bbox=dict(facecolor="white", edgecolor="none", alpha=.82, pad=1.2),
        ha="center", va="center", weight="bold")
ax.text(5.0, 1.03, "below the\ndiagonal:\nnot resolvable", fontsize=6.0, color="#6b7280",
        bbox=dict(facecolor="white", edgecolor="none", alpha=.82, pad=1.2),
        ha="center", va="bottom")
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="none", mec=FA, ms=4, label="frame A  161"),
                   Line2D([], [], marker="o", ls="", color=FB, alpha=.45, ms=3, label="frame B  1,267")],
          frameon=False, fontsize=6.3, loc="upper right", borderpad=.1)
tidy(ax)

# ---- (d) 誤判曲線 ----
ax = fig.add_subplot(gs[1, 1]); letter(ax, "d", -.20)
ax.set_title("No threshold reproduces that judgement", fontsize=7.6, loc="left", pad=6, color=INK)
ax.fill_between(T, 0, frac("B", "strict"), color=DISCARD, alpha=.20, lw=0)
ax.fill_between(T, frac("B", "strict"), frac("B", "strict") + frac("B", "loose"),
                color=ADMIT, alpha=.25, lw=0)
ax.plot(T, rateB, color=FB, lw=1.4)
ax.plot(T, rateA, color=FA, lw=1.4)
for x, st in ((3, "--"), (10, ":")):
    ax.axvline(x, color=DISCARD, lw=.9, ls=st, zorder=1)
iA, iB = int(np.argmin(rateA)), int(np.argmin(rateB))
for i, r_, c in ((iA, rateA, FA), (iB, rateB, FB)):
    ax.plot(T[i], r_[i], "o", ms=3.6, color=c, zorder=5)
ax.annotate(f"{rateA[iA]:.2f}%", (T[iA], rateA[iA]), (3.5, 3.0), fontsize=6.4, color=FA,
            arrowprops=dict(arrowstyle="-", lw=.5, color=FA))
ax.annotate(f"{rateB[iB]:.2f}%", (T[iB], rateB[iB]), (2.0, 20.0), fontsize=6.4, color=FB,
            arrowprops=dict(arrowstyle="-", lw=.5, color=FB))
ax.text(3.15, 45.5, "3-fold", fontsize=6.3, color=DISCARD)
ax.text(8.1, 45.5, "10-fold", fontsize=6.3, color=DISCARD)
ax.set_xlim(1.5, 10); ax.set_ylim(0, 48)
ax.set_xlabel("fixed fold-change threshold"); ax.set_ylabel("disagreement  (%)")
ax.set_xticks([2, 4, 6, 8, 10]); ax.set_xticklabels(["2×", "4×", "6×", "8×", "10×"])
ax.legend(handles=[Line2D([], [], color=FA, lw=1.4, label="frame A"),
                   Line2D([], [], color=FB, lw=1.4, label="frame B"),
                   Rectangle((0, 0), 1, 1, fc=DISCARD, alpha=.20, lw=0, label="discarded signal"),
                   Rectangle((0, 0), 1, 1, fc=ADMIT, alpha=.25, lw=0, label="admitted noise")],
          frameon=False, fontsize=6.3, loc="lower right", borderpad=.1)
tidy(ax)

for e in ("svg", "pdf", "png"):
    fig.savefig(os.path.join(HERE, f"Figure3_results.{e}"), bbox_inches="tight", dpi=240)
plt.close(fig)
n_os = sum(1 for r_, m in A if r_ >= m and r_ < 3)
print(f"✅ Figure 3　例 {EX} {ex_r:.2f}× vs MDR {ex_m:.2f}×　3× 下框架 A 過嚴 {n_os} 對"
      f"（CSV {CV[6]['A_strict']}）")

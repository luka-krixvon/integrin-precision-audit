#!/usr/bin/env python3
"""Figure 2 — METHODOLOGY flow chart。方框＋箭頭、短標籤、數字掛在邊上。"""
import csv, os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Polygon
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
mpl.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial"],
                     "svg.fonttype": "none", "pdf.fonttype": 42})
INK, GREY, PALE = "#111827", "#9ca3af", "#f4f5f7"
DROP, KEEP, POST, STRICT = "#b91c1c", "#0e7490", "#6d28d9", "#c2410c"

rows = [r for r in csv.DictReader([l for l in open(SRC, encoding="utf-8") if not l.startswith("#")])]
ok = [r for r in rows if r["censored"] == "0" and r["sd_nM"].strip() not in ("", "NA", "nan")]
n_all, n_fin = len(rows), len(ok); n_cen = n_all - n_fin
cvm = np.median([float(r["sd_nM"]) / float(r["ic50_nM"]) for r in ok])

TITLE_H, LINE_H, PAD = .021, .0165, .011     # 由行數決定框高，絕不重疊
def H(nlines): return PAD * 2 + TITLE_H + nlines * LINE_H

fig = plt.figure(figsize=(7.2, 6.0)); fig.patch.set_facecolor("white")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

def node(x, top, w, lines, label, ec=INK, fc="white", fs=7.4, sfs=6.4, lw=.8):
    h = H(len(lines)); y = top - h
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=2))
    ax.text(x + w/2, top - PAD, label, ha="center", va="top", fontsize=fs,
            weight="bold", color=INK, zorder=3)
    for k, ln in enumerate(lines):
        ax.text(x + w/2, top - PAD - TITLE_H - k * LINE_H, ln, ha="center", va="top",
                fontsize=sfs, color="#4b5563", zorder=3)
    return y

def diamond(cx, cy, w, h, label):
    ax.add_patch(Polygon([(cx, cy+h/2), (cx+w/2, cy), (cx, cy-h/2), (cx-w/2, cy)],
                         fc="white", ec=INK, lw=.8, zorder=2))
    ax.text(cx, cy, label, ha="center", va="center", fontsize=6.9, weight="bold",
            color=INK, zorder=3, linespacing=1.3)

def arr(p, q, c=INK, lw=.85, dash=None):
    a = FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=8.5, lw=lw, color=c,
                        zorder=1, shrinkA=0, shrinkB=0)
    if dash: a.set_linestyle(dash)
    ax.add_patch(a)
def seg(p, q, c=INK, lw=.85):
    ax.add_line(Line2D([p[0], q[0]], [p[1], q[1]], color=c, lw=lw, zorder=1))

CX, W = .262, .305; X = CX - W/2; XR = X + W
RX, RW = .452, .228
ax.text(.030, .980, "Figure 2", fontsize=10.5, weight="bold", va="top")
ax.text(.128, .980, "From a published table to a verdict on every pair", fontsize=8.4, va="top")

# ================= 主脈 =================
b = node(X, .930, W, [f"{n_all} ligand–subtype cells"], "Published matrix", fc=PALE)
arr((CX, b), (CX, .852))
diamond(CX, .820, .215, .064, "dispersion\nreported?")
arr((CX, .788), (CX, .742))
ax.text(CX + .013, .765, f"yes   {n_fin}", fontsize=6.4, ha="left", va="center", color=INK)
arr((CX + .1075, .820), (RX, .820))
ax.text((CX + .1075 + RX) / 2, .832, f"no   {n_cen}", fontsize=6.4, color=DROP,
        ha="center", va="bottom")
node(RX, .852, RW, ["carry no dispersion term", "no MDR can be formed"],
     "Censored at 10,000 nM", ec=DROP, fc="#fef4f4")

b = node(X, .742, W, ["both cells must carry a value"], "Form every comparison")
arr((XR, .712), (RX, .712), c=DROP)
y_sa = node(RX, .742, RW, ["253   one cell censored — direction only", "  96   both censored"],
            "Set aside", ec=DROP, fc="#fef4f4", sfs=6.2)
ax.text(RX + RW/2, y_sa - .013, "510 = 34 ligands × 15 subtype pairs", fontsize=6.0,
        color=GREY, ha="center", va="top", style="italic")

arr((CX, b), (CX, .632))
b = node(X, .632, W, ["A   same ligand, two subtypes            161",
                      "B   same subtype, two ligands        1,267"],
         "Two comparison frames", ec=KEEP, sfs=6.5)
arr((CX, b), (CX, .500))

# MDR 框：公式自己排版，不走 node()
TOP, HH = .500, .140; Y = TOP - HH
ax.add_patch(Rectangle((X, Y), W, HH, fc="white", ec=INK, lw=.8, zorder=2))
ax.text(CX, TOP - PAD, "Minimum detectable ratio", ha="center", va="top",
        fontsize=7.4, weight="bold", color=INK, zorder=3)
ax.text(CX, TOP - PAD - TITLE_H, "the smallest difference those two cells resolve",
        ha="center", va="top", fontsize=6.4, color="#4b5563", zorder=3)
ax.text(CX, Y + .060, r"$\mathrm{MDR}=\exp\!\left(\lambda\,\sigma_{\mathrm{pool}}\sqrt{2/n}\,\right)$",
        ha="center", va="center", fontsize=9.6, color=INK, zorder=3)
ax.text(CX, Y + .022, r"$\sigma_{\mathrm{pool}}=\sqrt{(\sigma_a^2+\sigma_b^2)/2}$"
        "    " r"$\sigma\approx\mathrm{CV}$", ha="center", va="center",
        fontsize=6.8, color="#4b5563", zorder=3)
arr((XR, .466), (RX, .466), c=GREY)
node(RX, .500, RW, ["n = 2, df = 2", f"CV median {cvm:.3f} over {n_fin} cells",
                    "λ = 4.3027 significance", "λ = 5.6535 power"],
     "Fixed inputs", ec=GREY, fc=PALE, sfs=6.2)

arr((CX, Y), (CX, .322))
b = node(X, .322, W, ["35 thresholds, 1.5× to 10×", "the two verdicts agree, or they do not"],
         "Compare with a fixed rule")

xl, xr = X + .072, X + .233
seg((CX, b), (CX, b - .030)); seg((xl, b - .030), (xr, b - .030))
arr((xl, b - .030), (xl, b - .058)); arr((xr, b - .030), (xr, b - .058))
yb = node(X + .004, b - .058, .132, ["resolvable,", "discarded"], "Over-strict",
          ec=STRICT, fc="#fff7ed", fs=7.1, sfs=6.2)
node(X + .169, b - .058, .132, ["unresolvable,", "admitted"], "Over-permissive",
     ec=KEEP, fc="#ecfeff", fs=7.1, sfs=6.2)
ax.text(CX, yb - .022, "four curves:   2 criteria × 2 frames", ha="center", va="center",
        fontsize=7.0, color=INK, weight="bold")

# ================= 右側驗證走道 =================
LX, LW = .700, .278
LANE_B = .222
ax.add_patch(Rectangle((LX, LANE_B), LW, .930 - LANE_B, fc="#fbfaff", ec=POST, lw=.8, zorder=0))
ax.text(LX + LW/2, .908, "VALIDATION", ha="center", va="center", fontsize=7.6,
        weight="bold", color=POST, zorder=3)
seg((LX + .022, .892), (LX + LW - .022, .892), c=POST, lw=.6)
ax.text(LX + .022, .874, "Frozen and hashed before execution", fontsize=6.9,
        weight="bold", color=INK, va="top")
node(LX + .022, .850, LW - .044, ["MDR permuted across pairs", "20,000 draws × 4 curves",
     "3 statistics, 12 one-sided p-values"], "Permutation null", fs=7.1, sfs=6.2)
node(LX + .022, .715, LW - .044, ["exact σ · n = 3 · bootstrap by ligand",
     "censored set · first-table subset", "tie conventions · SEM reading"],
     "Sensitivity, 7 pre-specified", fs=7.1, sfs=6.2)
ax.text(LX + .022, .580, "Added after the freeze, logged (incl. Bonferroni 0.0042)", fontsize=6.9,
        weight="bold", color=POST, va="top")
node(LX + .022, .556, LW - .044, ["r = 0 to 0.659", "rates at 3x and 10x do not fall"],
     "Correlated-error scan", ec=POST, fs=7.1, sfs=6.2)
node(LX + .022, .440, LW - .044, ["defined in the protocol, first computed before it",
     "recomputed after the freeze; 720 subtype orderings enumerated"],
     "Secondary endpoint", ec=POST, fs=7.1, sfs=6.2)
ax.text(LX + LW/2, .316, "marked as post-freeze wherever reported",
        ha="center", va="center", fontsize=6.4, color=POST, style="italic")
seg((LX + .048, .292), (LX + LW - .048, .292), c="#ddd6fe", lw=.6)
ax.text(LX + LW/2, .268, "protocol, scripts, result files, seeds\nand SHA-256 hashes are published",
        ha="center", va="center", fontsize=6.4, color=INK, linespacing=1.45)
arr((XR, .270), (LX, .270), c=POST, dash=(0, (3, 2)))

ax.text(.5, .044, "No new measurement enters at any stage.",
        ha="center", va="center", fontsize=7.8, color=INK, style="italic")
for e in ("svg", "pdf", "png"):
    fig.savefig(os.path.join(HERE, f"Figure2_methods.{e}"), bbox_inches="tight", dpi=240,
                facecolor="white")
plt.close(fig)
print(f"✅ Figure 2 flow chart　{n_all}／{n_fin}／{n_cen}　CV 中位 {cvm:.3f}")

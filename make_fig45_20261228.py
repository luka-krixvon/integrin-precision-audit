#!/usr/bin/env python3
"""Figures 4 and 5 for the precision audit (added 2026-12-28).

Figure 4 (post-freeze, deviation 35): what an unreported between-run standard deviation tau does
to the disagreement, under P-sig. Reads between_run_scan.csv (between_run_scan.py).
Figure 5: the minimum detectable ratio implied by a common coefficient of variation, and the
imprecision a fold-change threshold implies. Computed from the MDR formula of Section 2.4; the
only values taken from the matrix are the cell-level coefficients of variation shown for scale.
Writes Figure4_between_run.*, Figure5_cv_equivalence.* and cv_threshold_equivalence.csv.
No hand-entered data; the expected values below are checks only, and the script stops if any fails.
"""
import csv, math, os, statistics as st
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
for weight in ("normal", "bold"):                      # same rule as Figures 2 and 3: no silent font swap
    fm.findfont(fm.FontProperties(family="Arial", weight=weight), fallback_to_default=False)
mpl.rcParams.update({
    "font.family": "Arial", "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5, "axes.linewidth": .7, "pdf.fonttype": 42, "svg.fonttype": "path",
    "svg.hashsalt": "o12-fig45", "savefig.bbox": None,
})
ink, grey, pale, rule_c = "#142438", "#45566A", "#EEF3F7", "#DCE3EA"
blue, wine = "#183E87", "#972047"
DASH = (0, (4.2, 2.2))
REF, REF_PLATE, XMAX = (0.17, 0.22), 0.055, 0.40

def save(fig, name):
    for e in ("svg", "pdf", "png"):
        md = {"svg": {"Date": None}, "pdf": {"CreationDate": None, "ModDate": None}, "png": None}[e]
        fig.savefig(os.path.join(HERE, f"{name}.{e}"), dpi=600, facecolor="white", metadata=md)
    plt.close(fig)

def style(ax, ylog=False):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=rule_c, lw=.6); ax.set_axisbelow(True)
    ax.tick_params(length=3, width=.7, color=ink)

def title(ax, letter, text, sub, y=1.16, ys=1.04):
    ax.text(-0.13, y, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold", color=ink, va="bottom")
    ax.text(-0.02, y, text, transform=ax.transAxes, fontsize=11.5, fontweight="bold", color=ink, va="bottom")
    ax.text(-0.02, ys, sub, transform=ax.transAxes, fontsize=8.6, color=grey, va="bottom")

# ------------------------------------------------------------------ Figure 4
rows = [r for r in csv.DictReader(open(os.path.join(HERE, "between_run_scan.csv"), encoding="utf-8"))
        if r["crit"] == "P-sig" and float(r["tau_log10"]) <= XMAX + 1e-9]
def series(rule, frame):
    v = sorted((r for r in rows if r["rule"] == rule and r["frame"] == frame), key=lambda r: float(r["tau_log10"]))
    assert len(v) == 401, (rule, frame, len(v))
    return v
N = {f: int(series("WS", f)[0]["n"]) for f in "AB"}
assert N == {"A": 161, "B": 1267}
# checks against the frozen analysis and Section 3.7 (tau = 0 reproduces the main result)
z = {f: series("WS", f)[0] for f in "AB"}
assert (z["A"]["strict_3"], z["A"]["loose_3"], z["B"]["strict_3"], z["B"]["loose_3"]) == ("15", "0", "178", "1")
assert (z["A"]["strict_10"], z["B"]["strict_10"]) == ("51", "494")

fig, axs = plt.subplots(2, 2, figsize=(6.3, 6.3))
fig.subplots_adjust(left=.105, right=.985, top=.865, bottom=.165, hspace=.74, wspace=.30)
COL = {"A": blue, "B": wine}; LS = {"WS": "-", "fixed": DASH}
def refs(ax, labels):
    for t in (REF_PLATE,) + REF:
        ax.axvline(t, color=grey, lw=.7, ls=":", zorder=1)
    if labels:
        for t, s, ha in ((REF_PLATE, " 0.055", "left"), (REF[0], "0.17 ", "right"), (REF[1], " 0.22", "left")):
            ax.text(t, 1.012, s, transform=ax.get_xaxis_transform(), fontsize=7.4, color=grey, ha=ha, va="bottom")
for k, T in enumerate((3, 10)):
    ax = axs[0][k]; style(ax)
    for f in "BA":
        for rule in ("WS", "fixed"):
            v = series(rule, f); x, y = [], []
            for r in v:
                s, l = int(r[f"strict_{T}"]), int(r[f"loose_{T}"])
                x.append(float(r["tau_log10"])); y.append(100 * s / (s + l) if s + l else np.nan)
            ax.plot(x, y, color=COL[f], ls=LS[rule], lw=(2.4 if f == "B" else 1.1) if rule == "WS" else (1.8 if f == "B" else 1.0),
                    zorder=3 if f == "B" else 4)
    ax.axhline(50, color=ink, lw=.8, zorder=2)
    ax.text(0.262, 51.5, "even split", ha="left", va="bottom", fontsize=7.6, color=ink)
    refs(ax, True)
    ax.set_xlim(0, XMAX); ax.set_ylim(0, 104); ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Over-strict share of\ndisagreement (%)")
    ax.set_xlabel("Between-run SD τ (log10 units)")
    title(ax, "abcd"[k], f"Direction at {T}-fold", "Below 50%, over-permissive dominates", 1.25, 1.115)
# (c) MDRs converge, same-ligand frame
ax = axs[1][0]; style(ax)
for rule, band in (("WS", "#C9D4EA"), ("fixed", "#E3E6EA")):
    v = series(rule, "A"); x = [float(r["tau_log10"]) for r in v]
    lo, md, hi = ([float(r[c]) for r in v] for c in ("mdr_p10", "mdr_median", "mdr_p90"))
    ax.fill_between(x, lo, hi, color=band, alpha=.85 if rule == "WS" else .7, lw=0, zorder=1)
    ax.plot(x, md, color=blue, ls=LS[rule], lw=1.6 if rule == "WS" else 1.3, zorder=3)
ws = {round(float(r["tau_log10"]), 3): r for r in series("WS", "A")}
assert (ws[0.0]["mdr_p10"], ws[0.0]["mdr_p90"]) == ("1.4335", "2.7631")
assert (round(float(ws[0.17]["mdr_p10"]), 2), round(float(ws[0.17]["mdr_p90"]), 2)) == (3.00, 3.31)
for t in (3, 10):
    ax.axhline(t, color=ink, lw=.7, ls=(0, (1, 1.6)), zorder=2)
    ax.text(0.004, t * 1.06, f"{t}-fold", fontsize=7.6, color=ink, va="bottom")
refs(ax, True)
ax.set_yscale("log"); ax.set_ylim(1, 40); ax.set_xlim(0, XMAX)
ax.set_yticks([1, 2, 3, 5, 10, 20]); ax.set_yticklabels(["1", "2", "3", "5", "10", "20"])
ax.minorticks_off()
ax.set_ylabel("MDR (fold)"); ax.set_xlabel("Between-run SD τ (log10 units)")
title(ax, "c", "MDRs converge", "Same-ligand frame: median, 10th–90th percentile", 1.25, 1.115)
# (d) best single threshold
ax = axs[1][1]; style(ax)
for f in "BA":
    for rule in ("WS", "fixed"):
        v = series(rule, f)
        ax.plot([float(r["tau_log10"]) for r in v], [float(r["cont_min_pct"]) for r in v],
                color=COL[f], ls=LS[rule], lw=1.0 if rule == "WS" else .8, zorder=3 if f == "B" else 4, alpha=.95)
ref_max = max(float(r["cont_min_pct"]) for f in "AB" for rule in ("WS", "fixed")
              for r in series(rule, f) if round(float(r["tau_log10"]), 3) in REF)
assert abs(ref_max - 0.62) < 0.005, ref_max
refs(ax, True)
ax.set_xlim(0, XMAX); ax.set_ylim(0, 6.2)
ax.set_ylabel("Lowest disagreement any\nsingle threshold reaches (%)"); ax.set_xlabel("Between-run SD τ (log10 units)")
title(ax, "d", "Best single threshold", "Threshold free to take any value", 1.25, 1.115)
hand = [Line2D([], [], color=blue, lw=1.8, label="A  Same ligand (161)"),
        Line2D([], [], color=wine, lw=1.8, label="B  Same subtype (1,267)"),
        Line2D([], [], color=ink, lw=1.6, label="Welch–Satterthwaite critical value"),
        Line2D([], [], color=ink, lw=1.3, ls=DASH, label="Frozen critical value")]
leg = fig.legend(handles=hand, loc="lower center", ncol=2, frameon=False, fontsize=8.6,
                 bbox_to_anchor=(0.5, 0.0), handlelength=3.0, columnspacing=2.4)
for t, c in zip(leg.get_texts(), (blue, wine, ink, ink)):
    t.set_color(c); t.set_fontweight("bold") if c != ink else None
save(fig, "Figure4_between_run")

# ------------------------------------------------------------------ Figure 5
import sys
sys.path.insert(0, HERE)          # run with python -I: the script directory is not on the path
import compute_mdr_curve as cmc   # the frozen lambda constants at df = 2
LAM2 = cmc.LAMBDAS
def lam_sig(n):
    return LAM2["P-sig"] if n == 2 else float(stats.t.ppf(0.975, 2 * (n - 1)))
def mdr(c, n, lam):
    return math.exp(lam * c * math.sqrt(2 / n))
def c_implied(T, n, lam):
    return math.log(T) / (lam * math.sqrt(2 / n))
# checks: Table 4 of the earlier draft and the equivalences quoted in Section 4
T4 = {0.05: (1.24, 1.12, 1.09, 1.07), 0.10: (1.54, 1.25, 1.19, 1.14), 0.126: (1.72, 1.33, 1.24, 1.18),
      0.15: (1.91, 1.41, 1.30, 1.21), 0.20: (2.36, 1.57, 1.41, 1.29), 0.30: (3.64, 1.97, 1.68, 1.47)}
for c, exp_ in T4.items():
    got = tuple(round(mdr(c, n, lam_sig(n)), 2) for n in (2, 3, 4, 6))
    assert got == exp_, (c, got, exp_)
EQ = {"P-sig": (9.4, 16.1, 25.5, 53.5), "P-power": (7.2, 12.3, 19.4, 40.7)}
for crit, exp_ in EQ.items():
    got = tuple(round(100 * c_implied(T, 2, LAM2[crit]), 1) for T in (1.5, 2, 3, 10))
    assert got == exp_, (crit, got, exp_)
cells = [r for r in csv.DictReader((l for l in open(os.path.join(HERE, "kapp2017_IC50_matrix.csv"), encoding="utf-8")
                                    if not l.startswith("#"))) if r["censored"] == "0"]
cv = sorted(float(r["sd_nM"]) / float(r["ic50_nM"]) for r in cells)
assert len(cv) == 115 and round(st.median(cv), 3) == 0.126, (len(cv), st.median(cv))
med = st.median(cv)
assert (round(c_implied(3, 2, LAM2["P-sig"]) / med, 2), round(c_implied(10, 2, LAM2["P-sig"]) / med, 2)) == (2.03, 4.26)
with open(os.path.join(HERE, "cv_threshold_equivalence.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["quantity", "criterion", "n", "df", "lambda", "T_or_c", "value"])
    for crit in ("P-sig", "P-power"):
        for T in (1.5, 2, 3, 10):
            w.writerow(["c_implied_by_threshold", crit, 2, 2, LAM2[crit], T, "%.4f" % c_implied(T, 2, LAM2[crit])])
    for n in (2, 3, 4, 6):
        for c in (0.05, 0.10, med, 0.15, 0.20, 0.30):
            w.writerow(["mdr_at_common_cv", "P-sig", n, 2 * (n - 1), "%.6f" % lam_sig(n), "%.4f" % c,
                        "%.4f" % mdr(c, n, lam_sig(n))])
    w.writerow(["median_cell_cv", "", "", "", "", "", "%.4f" % med])

fig, axs = plt.subplots(1, 2, figsize=(6.3, 3.2))
fig.subplots_adjust(left=.095, right=.985, top=.79, bottom=.17, wspace=.42)
ax = axs[0]; style(ax)
xs = np.linspace(0, 0.60, 601)
shades = {2: blue, 3: "#4F6FA8", 4: "#8197C2", 6: "#AEBBD8"}
for n in (2, 3, 4, 6):
    ax.plot(100 * xs, [mdr(c, n, lam_sig(n)) for c in xs], color=shades[n], lw=1.9 if n == 2 else 1.4, zorder=3)
    ax.text(61, mdr(0.60, n, lam_sig(n)), f"n = {n}", color=shades[n], fontsize=8, fontweight="bold",
            ha="left", va="center", clip_on=False)
for t in (3, 10):
    ax.axhline(t, color=ink, lw=.7, ls=(0, (1, 1.6)), zorder=2)
    ax.text(0.8, t * 1.05, f"{t}-fold", fontsize=7.6, color=ink, va="bottom")
ax.axvline(100 * med, color=wine, lw=.9, ls=":", zorder=2)
ax.text(100 * med + 1.0, 6.2, "median cell\nof this matrix,\n12.6%", color=wine, fontsize=7.4, va="center", ha="left")
ax.plot(100 * np.array(cv), np.full(len(cv), 1.0), "|", color=wine, ms=7, mew=.7, alpha=.55, zorder=4, clip_on=False)
ax.set_yscale("log"); ax.set_ylim(1, 14); ax.set_xlim(0, 60)
ax.set_yticks([1, 1.5, 2, 3, 5, 10]); ax.set_yticklabels(["1", "1.5", "2", "3", "5", "10"]); ax.minorticks_off()
ax.set_xlabel("Common coefficient of variation c (%)"); ax.set_ylabel("MDR (fold), P-sig")
title(ax, "a", "MDR a precision implies", "n replicates per cell; ticks: the matrix's 115 cells")
ax = axs[1]; style(ax)
Ts = np.exp(np.linspace(math.log(1.5), math.log(10), 300))
for crit, ls in (("P-sig", "-"), ("P-power", DASH)):
    ax.plot(Ts, [100 * c_implied(T, 2, LAM2[crit]) for T in Ts], color=blue, ls=ls,
            lw=1.9 if crit == "P-sig" else 1.4, zorder=3)
for T in (1.5, 2, 3, 10):
    c = 100 * c_implied(T, 2, LAM2["P-sig"])
    ax.plot([T], [c], "o", color=blue, ms=4.2, zorder=4)
    off, ha, va = {1.5: ((6, -6), "left", "top"), 2: ((0, 8), "center", "bottom"),
                   3: ((-5, 6), "right", "bottom"), 10: ((-5, 6), "right", "bottom")}[T]
    ax.annotate(f"{c:.1f}%", (T, c), xytext=off, textcoords="offset points",
                color=blue, fontsize=7.8, fontweight="bold", ha=ha, va=va)
ax.axhline(100 * med, color=wine, lw=.9, ls=":", zorder=2)
ax.text(6.0, 100 * med + 1.0, "median cell, 12.6%", color=wine, fontsize=7.4, va="bottom", ha="center")
ax.set_xscale("log"); ax.set_xlim(1.45, 10.6); ax.set_ylim(0, 60)
ax.set_xticks([1.5, 2, 3, 5, 10]); ax.set_xticklabels(["1.5", "2", "3", "5", "10"]); ax.minorticks_off()
ax.set_xlabel("Fold-change threshold T"); ax.set_ylabel("c the threshold implies (%)")
title(ax, "b", "Precision a threshold implies", "Duplicates (n = 2), both cells at the same c")
hand = [Line2D([], [], color=blue, lw=1.9, label="P-sig"),
        Line2D([], [], color=blue, lw=1.4, ls=DASH, label="P-power")]
ax.legend(handles=hand, loc="upper left", frameon=False, fontsize=7.8, handlelength=2.6, borderaxespad=.2)
save(fig, "Figure5_cv_equivalence")
print("✅ Figure4_between_run.*、Figure5_cv_equivalence.*、cv_threshold_equivalence.csv")

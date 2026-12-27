#!/usr/bin/env python3
"""Figure S1 (post-freeze, deviation 34): the four permutation bands with the analytic expectation.
Observed curve, 20,000-draw null mean and pointwise 2.5-97.5% band from null_band_<crit>_<frame>.csv
(frozen-protocol run); analytic expectation from ext_analytic_null.csv (post_freeze_extensions.py).
No hand-entered values. Writes FigureS1_null_bands.{svg,pdf,png}."""
import csv, os
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial"],
    "font.size": 7, "axes.linewidth": .6, "xtick.labelsize": 6.6, "ytick.labelsize": 6.6,
    "axes.labelsize": 7.4, "svg.fonttype": "none", "pdf.fonttype": 42,
    "svg.hashsalt": "o12-figS1",
})
INK, GREY = "#111827", "#9ca3af"
ANALYTIC = "#c2410c"

rd = lambda f: list(csv.DictReader(open(os.path.join(HERE, f), encoding="utf-8")))
an = rd("ext_analytic_null.csv")
fig, axes = plt.subplots(2, 2, figsize=(6.3, 4.4), sharex=True)
for ax, (crit, frame) in zip(axes.flat, [("P-sig", "A"), ("P-sig", "B"), ("P-power", "A"), ("P-power", "B")]):
    band = rd(f"null_band_{crit}_{frame}.csv")
    T = [float(r["threshold"]) for r in band]
    pct = lambda k: [100 * float(r[k]) for r in band]
    ex = {float(r["T"]): 100 * float(r["E_rate"]) for r in an if r["crit"] == crit and r["frame"] == frame}
    n = next(r["n"] for r in an if r["crit"] == crit and r["frame"] == frame)
    med = float(next(r["median_MDR"] for r in an if r["crit"] == crit and r["frame"] == frame))
    ax.fill_between(T, pct("null_p2.5"), pct("null_p97.5"), color=GREY, alpha=.28, lw=0,
                    label="permutation 2.5–97.5% (pointwise)")
    ax.plot(T, pct("null_mean"), color=GREY, lw=1.6, label="permutation mean (20,000 draws)")
    ax.plot(T, [ex[t] for t in T], color=ANALYTIC, lw=.8, ls=(0, (2.2, 1.6)), label="analytic expectation")
    ax.plot(T, pct("observed"), color=INK, lw=1.0, marker="o", ms=1.8, label="observed")
    ax.axvline(med, color=INK, lw=.5, ls=":")
    ax.text(med, .97, f" median MDR {med:.2f}", transform=ax.get_xaxis_transform(), fontsize=5.8,
            va="top", ha="left", color=INK)
    ax.set_title(f"{crit}, frame {frame} (n = {int(n):,})", fontsize=7.2, loc="left")
    ax.set_xscale("log"); ax.set_xlim(1.45, 10.4)
    ax.set_xticks([1.5, 2, 3, 5, 10]); ax.set_xticklabels(["1.5", "2", "3", "5", "10"])
    ax.minorticks_off()
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
for ax in axes[1]: ax.set_xlabel("Fixed fold-change threshold")
for ax in axes[:, 0]: ax.set_ylabel("Disagreement with per-pair verdict (%)")
h, l = axes[0, 0].get_legend_handles_labels()
axes[0, 1].legend(h, l, frameon=False, fontsize=5.8, loc="lower right")
fig.tight_layout()
for e in ("svg", "pdf", "png"):
    fig.savefig(os.path.join(HERE, f"FigureS1_null_bands.{e}"), bbox_inches="tight", dpi=240,
                metadata={"Date": None} if e == "svg" else ({"CreationDate": None} if e == "pdf" else None))
print("✅ FigureS1_null_bands.{svg,pdf,png}")

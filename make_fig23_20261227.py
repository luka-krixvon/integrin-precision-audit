#!/usr/bin/env python3
"""Figure 2 and Figure 3 for the precision audit.

Default: render to BytesIO only.
Use --write in an authorised writable environment to export files.
"""

import csv
from pathlib import Path
from fractions import Fraction as Q
from io import BytesIO

import numpy as np
import matplotlib as mpl

mpl.use("Agg")

import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D


D = (
    Path(__file__).resolve().parent
    if "__file__" in globals()
    else Path.cwd()
)

# Do not silently substitute another font.
for weight in ("normal", "bold"):
    fm.findfont(
        fm.FontProperties(family="Arial", weight=weight),
        fallback_to_default=False,
    )

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": .7,
    "pdf.fonttype": 42,
    "svg.fonttype": "path",
    "savefig.bbox": None,
})

ink, grey, pale = "#142438", "#45566A", "#EEF3F7"
blue, wine = "#183E87", "#972047"
rust, teal = "#AB390C", "#006478"

W = 6.3


# ============================================================
# Input data and consistency checks
# ============================================================

def read(name):
    with (D / name).open(
        encoding="utf-8-sig", newline=""
    ) as f:
        return list(
            csv.DictReader(
                s for s in f if not s.startswith("#")
            )
        )


src = read("kapp2017_IC50_matrix.csv")
pairs = read("mdr_per_pair_P-sig.csv")

grid = sorted(
    read("mdr_curve_P-sig.csv"),
    key=lambda r: Q(r["threshold"]),
)

T = np.array([
    float(r["threshold"]) for r in grid
])

conv = sorted({
    float(r["T"])
    for r in read("ext_denominators.csv")
    if r["crit"] == "P-sig"
    and r["role"] == "convention"
})

# Exact decimal input for the threshold comparison.
# This preserves equality at T under deviation 27.

cell = {
    r["ligand"] + "|" + r["integrin"]:
        (Q(r["ic50_nM"]), Q(r["sd_nM"]))
    for r in src
    if r["censored"] == "0"
    and r["sd_nM"].strip()
}

nc = sum(
    r["censored"] == "1" for r in src
)

assert len(src) == len(cell) + nc
assert set(conv) <= set(T)

xy, rate, best = {}, {}, {}

for f in "AB":

    sub = [
        r for r in pairs if r["frame"] == f
    ]

    exact = []

    for r in sub:
        x, y = (
            cell[r[k]][0] for k in ("a", "b")
        )
        exact.append(max(x, y) / min(x, y))

    R = np.array(list(map(float, exact)))

    M = np.array([
        float(r["mdr"]) for r in sub
    ])

    stored_R = [
        float(r["ratio"]) for r in sub
    ]

    assert np.allclose(
        R, stored_R, rtol=1e-13, atol=0
    )

    xy[f] = M, R
    counts = []

    for g in grid:

        t = Q(g["threshold"])

        below = np.array([
            q < t for q in exact
        ])

        strict, loose, n = (
            int(g[f + "_" + k])
            for k in ("strict", "loose", "n")
        )

        assert (strict, loose, n) == (
            sum(below & (R >= M)),
            sum(~below & (R < M)),
            len(sub),
        ), (f, t)

        counts.append(strict + loose)

    counts = np.array(counts)

    # Recompute rates from integer counts.
    # The stored rate columns have only one decimal place.
    rate[f] = 100 * counts / len(sub)

    # Keep every tied grid minimum.
    best[f] = counts == counts.min()


# Worked example already used in Figure 1.

key = (
    "c(RGDyK)|a5b1",
    "c(RGDyK)|avb6",
)

ex, = [
    r for r in pairs
    if r["frame"] == "A"
    and {r["a"], r["b"]} == set(key)
]

values = np.array(
    [cell[k] for k in key],
    dtype=float,
)

cv = values[:, 1] / values[:, 0]
rms = np.sqrt(np.mean(cv ** 2))

ratio = float(ex["ratio"])
mdr = float(ex["mdr"])

assert mdr <= ratio < conv[0]


# ============================================================
# Figure 2 — Methods
# ============================================================

def methods():

    w, h = W * 72, 377

    fig = plt.figure(
        figsize=(W, h / 72)
    )

    a = fig.add_axes(
        [0, 0, 1, 1],
        xlim=(0, w),
        ylim=(h, 0),
    )

    a.axis("off")

    def txt(
        x, y, s, size=9,
        c=ink, b=False, ha="center"
    ):
        a.text(
            x, y, s,
            fontsize=size,
            color=c,
            weight="bold" if b else "normal",
            ha=ha,
            va="center",
        )

    def box(x, y, u, v, fc=pale):
        a.add_patch(
            Rectangle(
                (x, y), u, v,
                fc=fc,
                ec="none",
            )
        )

    def arr(x, y, u, v):
        a.add_patch(
            FancyArrowPatch(
                (x, y), (u, v),
                arrowstyle="-|>",
                color=grey,
                mutation_scale=9,
                lw=1,
                shrinkA=0,
                shrinkB=0,
            )
        )

    def head(y, s):
        txt(
            8, y, s, 10.5,
            ink, True, "left",
        )

    # --------------------------------------------------------
    # a. Source cells and eligible comparison frames
    # --------------------------------------------------------

    head(12, "a   Eligible pairs")

    box(8, 26, 87, 57)

    txt(
        51, 54,
        f"{len(src)} cells",
        10, ink, True,
    )

    branches = [
        (39, f"{len(cell)} with dispersion"),
        (71, f"{nc} censored"),
    ]

    for y, s in branches:

        arr(95, 54, 125, y)

        box(
            127, y - 12, 112, 24,
            "#E3F2F3" if y == 39 else pale,
        )

        txt(183, y, s)

    arr(239, 39, 273, 39)

    box(
        275, 26, 170, 57,
        "#E3F2F3",
    )

    frames = [
        (41, "A", "Same ligand"),
        (68, "B", "Same subtype"),
    ]

    for y, f, label in frames:

        txt(
            286, y,
            f + "   " + label,
            9, ink, True, "left",
        )

        txt(
            435, y,
            f"{len(xy[f][0]):,} pairs",
            9, ink, False, "right",
        )

    # --------------------------------------------------------
    # b. The two dispersions and the pair-specific MDR
    # --------------------------------------------------------

    head(
        104,
        "b   MDR for duplicate measurements",
    )

    txt(
        445, 104,
        ex["a"].split("|")[0] + "   ·   P-sig",
        9, grey, False, "right",
    )

    columns = [
        (54, "Mean ± SD (nM)"),
        (166, "CV = SD/mean"),
        (271, "RMS of CVs"),
        (392, "MDR = exp(λ × RMS)"),
    ]

    for x, s in columns:
        txt(x, 126, s, 9, grey)

    for y, (x, s), v in zip(
        (146, 172), values, cv
    ):

        box(8, y - 10, 92, 20)

        txt(
            54, y,
            f"{x:g} ± {s:g}",
        )

        arr(101, y, 122, y)

        box(124, y - 10, 84, 20)

        txt(
            166, y,
            f"{v:.3f}",
        )

        arr(
            209, y,
            231, 159 + (y - 159) * .23,
        )

    box(233, 144, 76, 30)

    txt(
        271, 159,
        f"{rms:.3f}",
        10, ink, True,
    )

    arr(310, 159, 336, 159)

    box(
        338, 144, 107, 30,
        "#E3F2F3",
    )

    txt(
        392, 159,
        f"{mdr:.2f}×",
        10.5, teal, True,
    )

    hi = max(values[:, 0])
    lo = min(values[:, 0])

    txt(
        8, 199,
        f"R = {hi:g} / {lo:g} = {ratio:.2f}×",
        9, ink, True, "left",
    )

    txt(
        445, 199,
        f"MDR ≤ R < {conv[0]:g}×",
        9, rust, True, "right",
    )

    # --------------------------------------------------------
    # c. Disagreement intervals
    # --------------------------------------------------------

    head(
        224,
        "c   Compare R with MDR and T",
    )

    txt(
        445, 224,
        f"{len(T)} thresholds   ·   "
        f"{T.min():g}× to {T.max():g}×",
        9, grey, False, "right",
    )

    intervals = [
        (
            257, rust,
            "Over-strict", "MDR", "T",
        ),
        (
            296, teal,
            "Over-permissive", "T", "MDR",
        ),
    ]

    for y, c, name, left, right in intervals:

        txt(
            8, y, name,
            9, c, True, "left",
        )

        txt(
            105, y,
            f"{left} ≤ R < {right}",
            9, ink, False, "left",
        )

        arr(209, y, 427, y)

        a.plot(
            [267, 366], [y, y],
            color=c,
            lw=4,
            solid_capstyle="butt",
        )

        endpoints = [
            (267, left, c),
            (366, right, "white"),
        ]

        for x, s, fc in endpoints:

            a.plot(
                x, y, "o",
                ms=6,
                mec=c,
                mfc=fc,
                mew=1.4,
            )

            txt(x, y - 12, s, 8.5)

        txt(
            440, y, "R",
            9, ink, True,
        )

    # --------------------------------------------------------
    # Analysis status
    # --------------------------------------------------------

    status = [
        (
            79,
            "Before freeze",
            "Descriptive MDRs\nand curves",
        ),
        (
            227,
            "Frozen plan",
            "Permutation null\nand sensitivity plan",
        ),
        (
            375,
            "Post-freeze additions",
            "Correlated and between-run\nerrors; conditional proportions",
        ),
    ]

    for x, s, t in status:

        box(x - 71, 319, 142, 52)

        txt(
            x, 331, s,
            9, ink, True,
        )

        txt(
            x, 353, t,
            8.5, grey,
        )

    return fig


# ============================================================
# Figure 3 — Results
# ============================================================

def results():

    fig = plt.figure(
        figsize=(W, 3.68)
    )

    a, b = [
        fig.add_axes(
            [x, .24, .377, .59]
        )
        for x in (.123, .597)
    ]

    def note(
        x, y, s,
        size=9, c=ink, bold=False
    ):
        fig.text(
            x, y, s,
            va="center",
            fontsize=size,
            color=c,
            weight="bold" if bold else "normal",
        )

    note(
        .016, .957,
        "a   Ratios and MDRs under P-sig",
        10.5, ink, True,
    )

    note(
        .523, .957,
        "b   Disagreement under P-sig",
        10.5, ink, True,
    )

    for ax in (a, b):

        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

        ax.tick_params(
            length=3, pad=3,
        )

        ax.set_axisbelow(True)

        ax.grid(
            axis="y",
            color="#DFE5EB",
            lw=.5,
        )

    # --------------------------------------------------------
    # a. Every eligible pair
    # --------------------------------------------------------

    a.set_xscale("log")
    a.set_yscale("log")

    m = max(
        v[0].max() for v in xy.values()
    )

    r = max(
        v[1].max() for v in xy.values()
    )

    top = np.ceil(m)

    a.set_xlim(.98, top * 1.025)
    a.set_ylim(.79, r * 1.4)

    a.plot(
        [1, top], [1, top],
        lw=1,
        color=ink,
        zorder=2,
    )

    a.scatter(
        *xy["B"],
        s=4,
        c=wine,
        alpha=.33,
        lw=0,
        zorder=1,
    )

    a.scatter(
        *xy["A"],
        s=13,
        facecolors="none",
        edgecolors=blue,
        lw=.75,
        zorder=3,
    )

    ticks = np.unique(
        np.r_[1, T.min(), np.arange(2, top + 1)]
    )

    a.set_xticks(
        ticks,
        [f"{x:g}" for x in ticks],
    )

    decades = 10 ** np.arange(
        int(np.log10(r)) + 1
    )

    a.set_yticks(
        decades,
        [f"{x:,}" for x in decades],
    )

    a.minorticks_off()

    a.set_xlabel(
        "Pair-specific MDR (fold)"
    )

    a.set_ylabel(
        "Observed ratio R (fold)"
    )

    note(
        .123, .886,
        "On or above the line   R ≥ MDR",
        8.5, grey,
    )

    # --------------------------------------------------------
    # b. P-sig threshold curves
    # --------------------------------------------------------

    for t in conv:

        b.axvline(
            t,
            ls=":",
            lw=1,
            color=grey,
            zorder=1,
        )

    styles = [
        ("A", blue, "-", "o"),
        ("B", wine, "--", "s"),
    ]

    for f, col, ls, marker in styles:

        y = rate[f]
        z = best[f]

        b.plot(
            T, y,
            color=col,
            ls=ls,
            lw=1.55,
        )

        b.plot(
            T[z], y[z],
            ls="none",
            marker=marker,
            ms=3.7,
            mfc=col,
            mec="white",
            mew=.45,
            zorder=4,
        )

        # Both legends are outside the data rectangles.

        pos = .094 if f == "A" else .036

        fig.add_artist(
            Line2D(
                [.085], [pos],
                transform=fig.transFigure,
                ls="",
                marker="o",
                ms=5,
                mfc="none" if f == "A" else col,
                mec=col,
            )
        )

        label = (
            "Same ligand"
            if f == "A"
            else "Same subtype"
        )

        note(
            .108, pos,
            f"{f}   {label}  ({len(xy[f][0]):,})",
            8.5, col, True,
        )

        fig.add_artist(
            Line2D(
                [.531, .586], [pos, pos],
                transform=fig.transFigure,
                ls=ls,
                color=col,
                lw=1.55,
            )
        )

        at = " and ".join(
            f"{v:g}×" for v in T[z]
        )

        note(
            .6, pos,
            f"{f}   {y.min():.2f}% at {at}",
            8.5, col, True,
        )

    b.set_xlim(
        T.min() - .15,
        T.max() + .25,
    )

    b.set_ylim(
        0,
        1.1 * max(
            y.max() for y in rate.values()
        ),
    )

    ticks = np.unique(
        np.r_[T.min(), T[T % 2 == 0], conv]
    )

    ticks = [
        v for v in ticks
        if v == T.min()
        or v - T.min() > .75
    ]

    b.set_xticks(
        ticks,
        [f"{v:g}" for v in ticks],
    )

    b.set_xlabel(
        "Fixed threshold T (fold)"
    )

    b.set_ylabel(
        "Disagreement (%)"
    )

    note(
        .597, .886,
        "Markers show grid minima",
        8.5, grey,
    )

    return fig


# ============================================================
# In-memory rendering and optional export
# ============================================================

def render(write=False):

    out = {}

    figures = [
        ("Figure2_methods", methods),
        ("Figure3_results", results),
    ]

    for name, draw in figures:

        fig = draw()

        for fmt in ("svg", "pdf", "png"):

            buf = BytesIO()

            fig.savefig(
                buf,
                format=fmt,
                dpi=600,
                facecolor="white",
            )

            key = name + "." + fmt
            out[key] = buf.getvalue()

            if write:
                (D / key).write_bytes(out[key])

        plt.close(fig)

    return out


if __name__ == "__main__":

    import sys

    images = render(
        write="--write" in sys.argv
    )

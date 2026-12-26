# Does the reported precision of a published selectivity matrix allow the differences that fold-change rules call selective?

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)
![Data: CC BY 4.0](https://img.shields.io/badge/Data-CC%20BY%204.0-lightgrey.svg)
![Python](https://img.shields.io/badge/python-3.11%2B-blue.svg)
<!-- DOI 鑄好後補：[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXXX) -->
<!-- 期刊錄取後補：[![Published](https://img.shields.io/badge/published-VENUE%20YEAR-blue.svg)](https://doi.org/DOI) -->

> Reproducible package for a per-pair precision audit of the RGD-binding integrin selectivity
> matrix of Kapp et al. (2017). Everything here is deterministic, runs on a laptop in seconds, and
> needs no GPU, no network and no API key. **What is computed** is whether the dispersion the source
> itself reports permits each pairwise difference to be called at all. **What is not claimed** is
> anything about systematic bias between assay formats, which this package does not and cannot
> address — that question was answered experimentally elsewhere and is discussed in the paper.

## TL;DR

For every pair of cells in the matrix we compute a **minimum detectable ratio (MDR)** from the
dispersion the source reports for those two cells, and ask whether the observed ratio clears it.
We then compare that per-pair verdict against fixed fold-change thresholds.

| | frame A (same ligand, across subtypes) | frame B (same subtype, across ligands) |
|---|---:|---:|
| comparisons | 161 | 1,267 |
| median MDR (P-sig) | 1.89 | 1.81 |
| misclassified by a 3-fold rule | **9.3%** | **14.1%** |
| misclassified by a 10-fold rule | **32.3%** | **39.0%** |

The headline is the **direction** of those errors, not their size: at both conventions almost every
disagreement is a difference the reported precision *can* resolve being called unselective —
15 of 15 and 52 of 52 in frame A, 178 of 179 and 494 of 494 in frame B. The cost of these
conventions on this matrix is paid almost entirely in discarded selectivity, not in admitted noise.

## Results

**1. No single fold-change threshold reproduces the per-pair verdict.** Sweeping the threshold over
a grid, the best one still misclassifies a few per cent: the frame A curve under P-sig bottoms out
at **4.35% at 2×**, frame B at **4.97% at 1.75×**.

**2. The best threshold sits near the median MDR** (2× against a median of 1.89; 1.75× against
1.81) — which is the point: the "best" threshold is not an independent fact, only a summary of the
precision distribution.

**Exceptions, stated as they came out.** Of the twelve pre-specified one-sided permutation tests,
exactly one is below 0.05 before correction (the depth of the frame B curve under P-sig, p = 0.011)
and **none survives** the Bonferroni threshold of 0.0042. Bootstrap resampling by ligand puts the
95% interval for the depth of the frame A curve under P-power at **0.00 to 4.79, which includes
zero** — the only one of the four intervals that does. The paper's claim therefore rests on the
*level* of the curves and on the one-directional character of the error, not on the depth or
position of any minimum.

**Robustness to the assumption most open to challenge.** The MDR is propagated under independent
errors. Recomputing at measured correlations between co-reported values raises the fixed-threshold
disagreement rates (frame B under P-sig: 14.1% → 20.7% at 3×) but does not close the curve: across
sixteen combinations of criterion, frame and correlation the minimum disagreement never falls below
**2.48%**.

## Data

`kapp2017_IC50_matrix.csv` — the two tables of Kapp et al. (2017), *Sci Rep* 7:39805
(doi:10.1038/srep39805, CC BY 4.0), transcribed for this work because no machine-readable form is
published. 34 ligands × 6 subtypes = 204 cells; **115 carry a dispersion term, 89 are censored and
carry none**, which is why one of the three comparison frames defined in the protocol could not be
evaluated at all.

How the transcription was produced and checked is stated in the file's own comment header and in
the paper. It has **not** been adjudicated independently of the transcription process.

> **Header correction, 2026-12-24.** The comment header was corrected to describe the 45 checking
> agents as independent language-model instances rather than as blind readers. **The 205 data rows
> are byte-for-byte unchanged** (SHA-256 of the non-comment rows, before and after:
> `068d3dc8cd882c48a8f6d6114551b17905f5462f30a0a45aacc28d362ac3bcd5`). The whole-file hash recorded
> in `PROTOCOL.md` and `DEVIATIONS.md` (`497d034d…`, 16,080 bytes) therefore no longer matches the
> file shipped here (`842fa2f6…`, 16,116 bytes); the difference is comment text only.

## Reproduce

Python 3.11+, `numpy`, `pandas`, `matplotlib`. No other dependencies.

    shasum -a 256 -c DISTRIBUTION.sha256   # every file in this package, as shipped
    shasum -a 256 -c PROTOCOL.sha256       # the frozen record — see the note below

    python compute_mdr_curve.py          # the four misclassification-rate curves + per-pair MDR
    python permutation_null.py           # Table S4, null bands  (20,000 draws, seed 20261224)
    python sensitivity.py                # Tables S5, S5b
    python r_scan.py                     # Tables S6, S7        (post-freeze, deviation 7)
    python secondary_endpoint.py         # Tables S8, S9        (post-freeze)
    python build_supplementary.py        # regenerates the Supplementary from the result files

    python make_fig1_overview.py         # Figure 1
    python make_fig2_flow.py             # Figure 2
    python make_figures.py               # Figure 3

Nothing needs editing first: every script finds its inputs beside itself.

> **One entry in `PROTOCOL.sha256` deliberately does not match, and here is why.** The scripts
> originally located the matrix through an absolute path on the machine where the analysis was run.
> For distribution that path was replaced by one relative to each script's own directory, so that
> the package carries no local paths. Six of the seven scripts changed are not covered by the freeze.
> The seventh, `compute_mdr_curve.py`, is, and its hash therefore moved from
> `b69c368817834141…` to `29f669f5f3412928…`.
>
> **`PROTOCOL.sha256` is left exactly as it was frozen**, so that line will report a mismatch. That
> is deliberate: the frozen record is evidence and is not edited after the fact. Use
> `DISTRIBUTION.sha256` to verify what you actually received. The change is recorded as deviation 11
> in `DEVIATIONS.md`, and it is inert: deleting all fourteen result files and regenerating them with
> the shipped scripts reproduces every one of them **byte for byte**, including the four still
> covered by `PROTOCOL.sha256` and the 20,000-draw permutation null.

## Repository layout

    PROTOCOL.md  PROTOCOL.sha256     the analysis protocol, frozen 2026-12-24, and its hashes
    DISTRIBUTION.sha256              hashes of every file as shipped (see Reproduce)
    si_assay_conditions.csv          assay conditions per subtype, used by secondary_endpoint.py
    DEVIATIONS.md                    every change made after that freeze, with its justification
    kapp2017_IC50_matrix.csv         the transcribed source matrix (CC BY 4.0, see Data)
    compute_mdr_curve.py             frozen · per-pair MDR and the four curves
    permutation_null.py              post-freeze · permutation null
    sensitivity.py                   post-freeze · pre-specified sensitivity analyses + bootstrap
    r_scan.py                        post-freeze · correlated-error scan (deviation 7)
    secondary_endpoint.py            post-freeze · scale-dependence of the ranking
    build_supplementary.py           regenerates the Supplementary tables from the result files
    make_fig1_overview.py  make_fig2_flow.py  make_figures.py      Figures 1-3
    mdr_*.csv  null_*.csv  sensitivity_*.csv  r_scan_*.csv  secondary_endpoint_summary.csv
                                     the result files every table and figure is read from
    Figure[123]_*.pdf  *.svg         the figures as they appear in the paper

## What is NOT in this repo (by design)

- **The manuscript and its build tooling.** This is the data and code package, not the paper.
- **A per-cell re-reading of the source tables.** One was attempted and then **removed from the
  work entirely**, because it could not be established that the values had been read by a person
  rather than by a model. Nothing from it is reported, and its files are not shipped.
- **Full texts of the cited literature.** They are under copyright.

## Map to the paper

| Paper element | Produced by | Read from |
|---|---|---|
| Table 1, Figure 3, §3.1–3.4 | `compute_mdr_curve.py` | `mdr_curve_*.csv`, `mdr_per_pair_*.csv` |
| §3.5, Table S4 | `permutation_null.py` | `null_summary.csv`, `null_band_*.csv` |
| §3.6, Tables S5, S5b | `sensitivity.py` | `sensitivity_summary.csv`, `sensitivity_bootstrap.csv` |
| §3.7, Tables S6, S7 | `r_scan.py` | `r_scan_summary.csv`, `r_scan_extended.csv` |
| §3.8, Tables S8, S9 | `secondary_endpoint.py` | `secondary_endpoint_summary.csv` |
| Figures 1, 2, 3 | `make_fig1_overview.py`, `make_fig2_flow.py`, `make_figures.py` | the matrix and the result files |
| Supplementary S1–S10 | `build_supplementary.py` | all of the above |

## Citation

See `CITATION.cff`.

## License

Code: [MIT](LICENSE). © 2026 Teng-Ruei Chen.
`kapp2017_IC50_matrix.csv` is transcribed from Tables 1 and 2 of Kapp et al. 2017
(*Sci Rep* 7:39805), published under CC BY 4.0, and carries that licence and its attribution.
This record as a whole is registered under CC BY 4.0 for that reason.

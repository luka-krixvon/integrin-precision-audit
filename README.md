# Per-pair precision audit of a published integrin selectivity matrix

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)
![Data: CC BY 4.0](https://img.shields.io/badge/Data-CC%20BY%204.0-lightgrey.svg)
![Python](https://img.shields.io/badge/python-3.11-blue.svg)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25644151.svg)](https://doi.org/10.5281/zenodo.25644151)
<!-- 期刊錄取後補：[![Published](https://img.shields.io/badge/published-VENUE%20YEAR-blue.svg)](https://doi.org/DOI) -->

Data and code for a precision audit of the RGD-binding integrin selectivity matrix published by
Kapp et al. (2017). The question is narrow: for each pair of cells in that matrix, does the
dispersion the source itself reports allow the two potencies to be called different?

The audit says nothing about systematic bias between assay formats. That is a separate problem,
it was settled experimentally by others, and the paper discusses it there.

Runs on a laptop in under two minutes. No GPU, no network access.

## TL;DR

Each pair of cells for which both cells report a dispersion gets a **minimum detectable ratio
(MDR)**, computed from those two dispersions. Of the 204 cells, 115 carry one; the remaining 89 are
censored at the assay ceiling. If the observed ratio clears the MDR, the difference is resolvable. We then
check fixed fold-change thresholds against that verdict.

| | frame A (same ligand, across subtypes) | frame B (same subtype, across ligands) |
|---|---:|---:|
| comparisons | 161 | 1,267 |
| median MDR (P-sig) | 1.89 | 1.81 |
| misclassified by a 3-fold rule | 9.3% | 14.1% |
| misclassified by a 10-fold rule | 31.7% | 39.0% |

What matters is which way those errors run. At both conventions almost every disagreement is a
difference the reported precision can resolve, being called unselective: 15 of 15 and 51 of 51 in
frame A, 178 of 179 and 494 of 494 in frame B. Read from the side of the label, 15 of the 36
frame-A comparisons a 3-fold rule calls unselective clear their own MDR, and 51 of the 72 at
10-fold do.

Both statements take the reported dispersion as the whole error of each comparison. How far they
survive variation between runs that the source does not report is the last paragraph of Results.

## Results

**No fold-change threshold reproduces the per-pair verdict.** Across the 35-point grid under
P-sig, the best value still misclassifies several per cent: 4.35% in frame A, at 2× and 2.25×,
which tie, and 4.97% at 1.75× in frame B. Off the grid a threshold can do slightly better — 2.095×
gives 5 of 161 — but none reaches zero. One threshold can reproduce every verdict only if the
largest ratio below its own MDR is smaller than the smallest ratio at or above its own MDR; that
fails on all four curves, and letting the threshold take any value lowers the frame B minimum only
from 63 to 60 (Table S11).

**The best threshold lands near the median MDR** (1.89 in frame A; 1.81 in frame B). Where it lands
depends on the observed ratios, on the MDR paired with each of them and on the grid examined, so
that proximity is not independent evidence for any cutoff. Under random pairing of ratios and MDRs
the expected curve reaches its minimum over continuous thresholds on an interval containing the
median MDR, so proximity of the observed minimum to the median does not by itself point to structure
in the pairing (Table S14, Figure S1).

**Where the evidence is weak, it is weak.** Three statistics were computed on each of four curves, giving twelve reported one-sided
permutation p-values.
One falls below 0.05 before correction: the depth of the frame B curve under P-sig, at p = 0.011.
None survives the Bonferroni threshold of 0.0042. Bootstrap resampling by ligand puts the 95%
interval for the depth of the frame A curve under P-power at 0.00 to 4.79, which includes zero. It
is the only one of the four intervals that does. The paper's claim rests on the level of the curves
and on the error running almost entirely in one direction, not on the depth or position of any
minimum.

**Correlated errors do not reverse the direction.** The main analysis assumes independent
measurement errors. A non-negative error correlation cannot increase any pair's MDR, so at every
threshold the over-strict count cannot fall and the over-permissive count cannot rise; a check at
701 values of r found no exception (Table S12). The total can nevertheless dip. The correlation
cannot be estimated from this single-source matrix; at r = 0.659, a value borrowed from published
GPCR binding data, the 3× disagreement in frame B under P-sig rises from 14.1% to 20.7%. Across the
sixteen combinations of criterion, frame and correlation in Table S7, the smallest disagreement on
the extended threshold grid is 2.48%.

**Unreported variation between runs could.** The reported dispersion is a spread of duplicates.
The source referenced every IC50 to an internal standard on the same plate but does not say how,
or which cells shared a plate. A post-freeze scan (deviation 35) adds a between-run standard
deviation τ, treating the two cells of every comparison as measured in different runs with
independent run effects; its design was written and hashed before it was run. Under P-sig the
disagreement stays predominantly over-strict for τ up to 0.055 log10 units, the matrix's median
dispersion for a single determination, a reference value added after the scan. At τ = 0.17 and
0.22, the pIC50 standard deviations reported for two enzyme-assay standards measured repeatedly in
one laboratory (Kalliokoski et al. 2013), the 3× direction reverses under both critical values,
and under P-sig a single threshold, chosen separately for each frame, reference value and critical
value, reproduces the per-pair verdict for all but at most 0.62% of comparisons (Table S15,
Figure 4).

## Data

`kapp2017_IC50_matrix.csv` holds the two tables of Kapp et al. (2017), *Sci Rep* 7:39805
(doi:10.1038/srep39805, CC BY 4.0). No machine-readable version is published, so the tables were
transcribed for this work. 34 ligands × 6 subtypes gives 204 cells. 115 carry a dispersion term and
89 are censored without one, which is why one of the three comparison frames defined in the
protocol could not be evaluated.

How the transcription was produced and checked is recorded in the file's own comment header and in
the paper. It has not been adjudicated independently of the transcription process.

`si_assay_conditions.csv` lists the coating protein, coating concentration and internal standard
for each of the six subtypes, taken from the Methods and Supplementary Information of the same
paper. `secondary_endpoint.py` reads it.

> **Header correction, 2026-12-24.** The comment header was corrected to describe the 45 checking
> agents as independent language-model instances rather than as blind readers. The 204 data rows and
> the column-name line are unchanged, byte for byte: the SHA-256 of those 205 non-comment lines is
> `068d3dc8cd882c48a8f6d6114551b17905f5462f30a0a45aacc28d362ac3bcd5` before and after. The
> whole-file SHA-256 recorded in `DEVIATIONS.md` (`497d034d…`, 16,080 bytes; `PROTOCOL.md` records
> the MD5 of the same file) therefore no longer matches the file shipped here. The header was
> corrected once more on 2026-12-26 (deviation 13), so the file now hashes to `424af653…`,
> 16,205 bytes. Every difference is comment text.

## Reproduce

Python 3.11 with `numpy`, `pandas` and `matplotlib`, plus `scipy` for `between_run_scan.py` and `make_fig45_20261228.py`.
Nothing else. The results shipped here were produced with Python 3.11.15, numpy 2.2.6,
pandas 3.0.3, matplotlib 3.10.9 and scipy 1.14.1; see `requirements.txt`. Figures 2 and 3 are set
in Arial, and their script stops rather than substitute another font.

    shasum -a 256 -c DISTRIBUTION.sha256   # every deposited file except the list itself
    shasum -a 256 -c PROTOCOL_ERRATUM_20261227.sha256   # the current files, after the erratum below
    shasum -a 256 -c PROTOCOL.sha256       # the frozen record; five entries will not match, see below

    python compute_mdr_curve.py          # per-pair MDR and the four curves
    python permutation_null.py           # Table S4 and null_band_*.csv (20,000 draws, seed 20261224)
    python sensitivity.py                # Tables S5 and S5b (bootstrap seed 20261224)
    python r_scan.py                     # Tables S6 and S7 (post-freeze, deviation 7)
    python secondary_endpoint.py         # Tables S8 and S9
    python overlap_sets.py               # the set overlaps quoted in Table S8
    python post_freeze_extensions.py     # Tables S10-S14 (post-freeze, deviations 30-34)
    python between_run_scan.py           # Table S15 (post-freeze, deviation 35)

    python make_fig1_overview.py         # Figure 1
    python make_fig23_20261227.py --write  # Figures 2 and 3 (without --write it only renders in memory)
    python make_figS1.py                 # Figure S1 (needs post_freeze_extensions.py first)
    python make_fig45_20261228.py        # Figures 4 and 5, cv_threshold_equivalence.csv (needs between_run_scan.py first)

    python build_supplementary.py        # writes SUPPLEMENTARY.md from the result files
    python build_supplementary_en.py     # writes the English Supplementary from that file

Every script finds its inputs beside itself, so nothing needs editing first. `build_supplementary.py`
writes a Chinese-language `SUPPLEMENTARY.md`; the English Supplementary submitted with the paper is
derived from it. That output is not shipped here because it is regenerated from the result files.

> **Five entries in `PROTOCOL.sha256` will not match, and that is deliberate.** Two separate changes
> account for them, and both are recorded.
>
> The first is distribution-only. The scripts originally located the matrix by an absolute path on
> the machine the analysis ran on; for distribution that path was replaced by one relative to each
> script's own directory, so the package carries no local paths. That is deviation 11 in
> `DEVIATIONS.md`, and it changes no number.
>
> The second is an erratum, dated 2026-12-27 and recorded as deviation 27. The protocol specifies
> that an observed ratio **at or above** the threshold counts as resolvable. The scripts computed
> that ratio in binary floating point, so two comparisons whose exact ratio equals a threshold —
> 13.2 / 1.32 = 10 and 2.3 / 0.46 = 5 — came out a fraction below it and were classified the wrong
> way. The ratio is now formed from the source's decimal strings as an exact rational number. Four
> counts change, all at thresholds no conclusion rests on: at 10-fold in the same-ligand frame,
> 52 to 51 under P-sig and 44 to 43 under P-power; at 5-fold in the same-subtype frame, 328 to 327
> and 260 to 259. The pointwise permutation band at those same thresholds shifts with them, and 235
> rows of the per-pair files move in their last digit. Nothing else moves — not a single per-pair
> MDR, not the minimum of any curve, not any 3-fold count, not the permutation summary statistics
> or which of them clear their null, not the bootstrap intervals.
>
> `PROTOCOL.sha256` is left exactly as frozen, because a frozen record is evidence and is not edited
> afterwards; `PROTOCOL.md` itself still matches it. `PROTOCOL_ERRATUM_20261227.sha256` covers the
> files as they now stand, and `DISTRIBUTION.sha256` covers everything you received. The erratum is
> inert in the same sense as before: delete the result files, run the shipped scripts, and every one
> comes back byte for byte, including the 20,000-draw permutation null.

## Repository layout

    PROTOCOL.md  PROTOCOL.sha256     the analysis protocol, frozen 2026-12-24, and its hashes
    DEVIATIONS.md                    every change made after that freeze, with its justification
    DISTRIBUTION.sha256              hashes of the 64 files it lists (see Reproduce)
    kapp2017_IC50_matrix.csv         the transcribed source matrix (CC BY 4.0, see Data)
    si_assay_conditions.csv          per-subtype assay conditions, from the same paper
    compute_mdr_curve.py             frozen · per-pair MDR and the four curves
    permutation_null.py              post-freeze · permutation null
    sensitivity.py                   post-freeze · pre-specified sensitivity analyses and bootstrap
    r_scan.py                        post-freeze · correlated-error scan (deviation 7)
    overlap_sets.py                  post-freeze · set overlaps for Table S8 (deviation 28)
    post_freeze_extensions.py        post-freeze · Tables S10-S14 (deviations 30-34)
    between_run_scan.py              post-freeze · between-run variation scan, Table S15 (deviation 35)
    敏感度分析_跨次變異_設計_20261227.md  and  .sha256
                                     the design of that scan, in Chinese, written and hashed before it
                                     was run; shipped unedited, because its hash is the record
    secondary_endpoint.py            post-freeze · scale-dependence of the ranking
    build_supplementary.py           regenerates the Supplementary tables from the result files
    build_supplementary_en.py        renders the English Supplementary from that output
    make_fig1_overview.py  make_fig23_20261227.py                  Figures 1-3
    make_fig45_20261228.py           post-freeze · Figures 4 and 5 (deviations 29 and 35)
    make_figS1.py                    Figure S1
    mdr_*.csv  null_*.csv  sensitivity_*.csv  r_scan_*.csv  secondary_endpoint_summary.csv  ext_*.csv
    between_run_*.csv  cv_threshold_equivalence.csv
                                     the result files every table and figure is read from
    Figure[1-5]_*.pdf  FigureS1_*.pdf  *.svg
                                     the figures as submitted; redrawing them changes only embedded
                                     timestamps and matplotlib's random element ids
    requirements.txt                 the versions the shipped results were produced with

## What is not in this repo

- The manuscript and the scripts that build it. This is the data and code package.
- A per-cell re-reading of the source tables. One was started and then dropped, because it could not
  be established that the values had been read by a person rather than by a model. Nothing from it
  is reported in the paper and its working files are not shipped. See the end of `DEVIATIONS.md`.
- Full texts of the cited literature, which are under copyright.
- The working notes that the deviation-35 design file refers to by path: an internal review note and
  the full text of Kalliokoski et al. (2013). The design file names them as they stood when it was
  hashed.

## Map to the paper

| Paper element | Produced by | Numbers live in |
|---|---|---|
| Table 3, Figure 3, §3.1–3.4 | `compute_mdr_curve.py` | `mdr_curve_*.csv`, `mdr_per_pair_*.csv` |
| §3.5, Table S4 | `permutation_null.py` | `null_summary.csv`, `null_band_*.csv` |
| §3.6, Tables S5 and S5b | `sensitivity.py` | `sensitivity_summary.csv`, `sensitivity_bootstrap.csv` |
| §3.7, Tables S6 and S7 | `r_scan.py` | `r_scan_summary.csv`, `r_scan_extended.csv` |
| §3.8, Tables S8 and S9 | `secondary_endpoint.py`, `overlap_sets.py` | `secondary_endpoint_summary.csv`, `overlap_sets.csv` |
| §3.3–3.5, §3.7, Tables S10–S14 | `post_freeze_extensions.py` | `ext_*.csv` |
| §3.7, Table S15, Figure 4 | `between_run_scan.py`, `make_fig45_20261228.py` | `between_run_scan.csv`, `between_run_summary.csv` |
| §4.3, Figure 5 | `make_fig45_20261228.py` | `cv_threshold_equivalence.csv` |
| Figures 1–5 | `make_fig1_overview.py`, `make_fig23_20261227.py`, `make_fig45_20261228.py` | `Figure[1-5]_*.pdf` and `.svg` |
| Figure S1 | `make_figS1.py` | `FigureS1_null_bands.pdf` and `.svg` |
| Supplementary S1–S16 | `build_supplementary.py`, then `build_supplementary_en.py` | all of the above, plus `PROTOCOL.sha256` for S16 |

## Citation

See `CITATION.cff`.

## License

Code: [MIT](LICENSE). © 2026 Teng-Ruei Chen.

`kapp2017_IC50_matrix.csv` and `si_assay_conditions.csv` are taken from Kapp et al. 2017
(*Sci Rep* 7:39805), published under CC BY 4.0, and carry that licence and its attribution. The
record as a whole is registered under CC BY 4.0 for that reason.

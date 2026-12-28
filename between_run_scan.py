#!/usr/bin/env python3
"""
O-12 post-freeze sensitivity analysis: unreported between-run variation
=======================================================================
Deviation 35 (2026-12-27). Not in the frozen protocol. The design was written and
hashed before this script was first run:
  敏感度分析_跨次變異_設計_20261227.md  (SHA-256 in the .sha256 file beside it)

Model. The source's `±` is the SD of duplicates measured within one run. If each
run also carries an effect b with SD tau that the source does not report, the
variance of the log ratio of two cells measured in different runs is
    u + 2 tau^2,   u = (s1^2 + s2^2) / n   (the frozen expression, s = CV, n = 2).
Cells measured in the same run share b, which cancels; partial sharing with
correlation rho_b gives u + 2 tau^2 (1 - rho_b), i.e. the unshared result at
tau * sqrt(1 - rho_b). Scanning the unshared case therefore covers every degree of
sharing.

Multipliers (both reported):
  WS     Welch-Satterthwaite: u has 2 df (frozen), 2 tau^2 is treated as known in
         each scenario, nu = 2 (u + 2 tau^2)^2 / u^2. P-sig: t_0.975(nu). P-power:
         the noncentrality giving 80% power for the two-sided t test at df nu.
  fixed  the frozen constants 4.3027 / 5.6535, as in the correlated-error scan.
Since nu >= 2, MDR_WS <= MDR_fixed: the fixed multiplier gives the earliest reversal.
At tau = 0 both reduce to the frozen analysis, computed with the frozen expression.

tau is given in log10 units (0.000-0.600, step 0.001); tau_ln = tau * ln 10.
Reference values 0.17 and 0.22: Kalliokoski et al. 2013, SD of pIC50 of in-house
assay standards across runs.

Outputs: between_run_scan.csv (every tau), between_run_summary.csv (reversal
points and reference values). CPU only, no network.
"""
import csv, math, os, sys
from fractions import Fraction as F
import numpy as np
from scipy import stats, optimize, interpolate

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compute_mdr_curve as cmc  # noqa: E402  (loading, pairing: the frozen rules)

LAM = {"P-sig": 4.3027, "P-power": 5.6535}
N = 2
GRID = [i / 4 for i in range(6, 41)]
TAU = [round(0.001 * i, 3) for i in range(0, 601)]
REF = (0.17, 0.22)
LN10 = math.log(10.0)
CURVES = [(c, f) for c in ("P-sig", "P-power") for f in ("A", "B")]
RULES = ("WS", "fixed")


# ---- multipliers ---------------------------------------------------------------------
def _lam_pow_exact(nu):
    c = stats.t.ppf(0.975, nu)
    g = lambda d: stats.nct.sf(c, nu, d) + stats.nct.cdf(-c, nu, d) - 0.8
    return optimize.brentq(g, 0.01, 60.0, xtol=1e-12)


_NU_TAB = np.exp(np.linspace(math.log(2.0), math.log(1e6), 4000))
_POW_TAB = np.array([_lam_pow_exact(v) for v in _NU_TAB])
_POW_SPL = interpolate.CubicSpline(np.log(_NU_TAB), _POW_TAB)   # first run: linear interpolation failed the 1e-6 self-check (5.2e-6 near nu = 3); no result had been computed
_z = stats.norm.ppf(0.975)
_POW_INF = optimize.brentq(lambda d: stats.norm.sf(_z - d) + stats.norm.cdf(-_z - d) - 0.8, 0.5, 10)


def lam_ws(crit, nu):
    nu = np.asarray(nu, dtype=float)
    if crit == "P-sig":
        return stats.t.ppf(0.975, nu)
    out = _POW_SPL(np.log(np.minimum(nu, 1e6)))
    return np.where(nu > 1e6, _POW_INF, out)


def check_multipliers():
    assert round(float(stats.t.ppf(0.975, 2)), 4) == 4.3027
    assert round(_lam_pow_exact(2), 4) == 5.6535 and round(_lam_pow_exact(4), 4) == 3.7611
    assert round(float(stats.t.ppf(0.975, 4)), 4) == 2.7764
    rng = np.random.default_rng(20261227)
    worst = 0.0
    for v in np.exp(rng.uniform(math.log(2.0), math.log(1e6), 60)):
        worst = max(worst, abs(float(lam_ws("P-power", v)) - _lam_pow_exact(v)))
    assert worst < 1e-9, worst
    return worst


# ---- data ------------------------------------------------------------------------------
def recs(cells, frame):
    out = []
    for ka, kb in cmc.pairs(cells, frame):
        c1, c2 = cells[ka], cells[kb]
        if c1["sd"] is None or c2["sd"] is None:
            continue
        hi, lo = (c1, c2) if c1["ic"] >= c2["ic"] else (c2, c1)
        ratio = float(F(hi["ic_s"]) / F(lo["ic_s"]))      # exact rational, as in the frozen script
        s1, s2 = c1["sd"] / c1["ic"], c2["sd"] / c2["ic"]
        sp = math.sqrt((s1 * s1 + s2 * s2) / 2)
        out.append(dict(a="|".join(ka), b="|".join(kb), R=ratio, sp=sp))
    return out


def mdr(v, crit, rule, tau):
    sp = np.array([r["sp"] for r in v])
    if tau == 0:                                          # the frozen expression, verbatim
        return np.array([math.exp(LAM[crit] * s * math.sqrt(2 / N)) for s in sp])
    u = sp * sp * (2 / N)
    k = 2 * (tau * LN10) ** 2
    se = np.sqrt(u + k)
    if rule == "fixed":
        return np.exp(LAM[crit] * se)
    nu = 2 * (u + k) ** 2 / (u * u)
    return np.exp(lam_ws(crit, nu) * se)


# ---- counts ----------------------------------------------------------------------------
def counts(R, M, T):
    return int(np.sum((R < T) & (R >= M))), int(np.sum((R >= T) & (R < M)))


def continuous_min(R, M, lo_bound=1.0, hi_bound=math.inf):
    """Minimum disagreements over thresholds T in (lo_bound, hi_bound]; D(T) is constant
    on (r_{k-1}, r_k] for the sorted distinct ratios r_k (deviation 31's construction)."""
    cuts = sorted(set(R.tolist()))
    edges = [-math.inf] + cuts + [math.inf]
    best, where = None, []
    for lo, hi in zip(edges[:-1], edges[1:]):
        if hi <= lo_bound or lo >= hi_bound:
            continue
        T = hi if math.isfinite(hi) else lo + 1.0
        d = sum(counts(R, M, T))
        a, b = max(lo, lo_bound), min(hi, hi_bound)
        if best is None or d < best:
            best, where = d, [(a, b)]
        elif d == best:
            where.append((a, b))
    return best, where


def fmt_int(w):
    m = []                                    # merge adjacent pieces (a, b] (b, c] -> (a, c]
    for a, b in w:
        if m and m[-1][1] == a:
            m[-1] = (m[-1][0], b)
        else:
            m.append((a, b))
    w = m
    return "; ".join(f"({a:.4f}, {b:.4f}]" if math.isfinite(b) else f"({a:.4f}, inf)" for a, b in w)


# ---- main ------------------------------------------------------------------------------
def main():
    worst = check_multipliers()
    cells = cmc.load()
    data = {(c, f): recs(cells, f) for c, f in CURVES}
    Rarr = {k: np.array([r["R"] for r in v]) for k, v in data.items()}

    # R3: reproduction at tau = 0 ------------------------------------------------------
    for c in ("P-sig", "P-power"):
        with open(os.path.join(HERE, f"mdr_per_pair_{c}.csv"), encoding="utf-8") as f:
            ref = list(csv.DictReader(f))
        mine = data[(c, "A")] + data[(c, "B")]
        M0 = np.concatenate([mdr(data[(c, "A")], c, "WS", 0), mdr(data[(c, "B")], c, "WS", 0)])
        assert len(ref) == len(mine) == len(M0)
        for x, y, m in zip(ref, mine, M0):
            assert x["a"] == y["a"] and x["b"] == y["b"], (x, y)
            assert float(x["ratio"]) == y["R"] and float(x["mdr"]) == float(m), (x, y, m)
        with open(os.path.join(HERE, f"mdr_curve_{c}.csv"), encoding="utf-8") as f:
            cur = list(csv.DictReader(f))
        for row in cur:
            T = float(row["threshold"])
            for fr in ("A", "B"):
                S, L = counts(Rarr[(c, fr)], mdr(data[(c, fr)], c, "WS", 0), T)
                assert (S, L) == (int(row[f"{fr}_strict"]), int(row[f"{fr}_loose"])), (c, fr, T)
    with open(os.path.join(HERE, "ext_order_criterion.csv"), encoding="utf-8") as f:
        oc = {(r["crit"], r["frame"]): int(r["continuous_min_disagreements"]) for r in csv.DictReader(f)}
    for c, fr in CURVES:
        d_rest, _ = continuous_min(Rarr[(c, fr)], mdr(data[(c, fr)], c, "WS", 0), 1.5, 10.0)
        assert d_rest == oc[(c, fr)], (c, fr, d_rest, oc[(c, fr)])
    print(f"R3 OK: per-pair MDR (1,428 pairs x 2 criteria), 280 curve counts and 4 continuous minima "
          f"reproduce the frozen files at tau = 0; P-power multiplier table max error {worst:.1e}")

    # scan ---------------------------------------------------------------------------
    rows = []
    for rule in RULES:
        for c, fr in CURVES:
            R = Rarr[(c, fr)]
            for tau in TAU:
                M = mdr(data[(c, fr)], c, rule, tau)
                s3, l3 = counts(R, M, 3.0)
                s10, l10 = counts(R, M, 10.0)
                g = [sum(counts(R, M, T)) for T in GRID]
                gmin = min(g)
                cmin, cw = continuous_min(R, M)
                rows.append(dict(rule=rule, crit=c, frame=fr, tau_log10=f"{tau:.3f}", n=len(R),
                                 mdr_median=round(float(np.median(M)), 4),
                                 mdr_p10=round(float(np.percentile(M, 10)), 4),
                                 mdr_p90=round(float(np.percentile(M, 90)), 4),
                                 n_resolvable=int(np.sum(R >= M)),
                                 strict_3=s3, loose_3=l3, strict_10=s10, loose_10=l10,
                                 grid_min=gmin,
                                 grid_argmin=";".join(f"{GRID[i]:g}" for i, d in enumerate(g) if d == gmin),
                                 cont_min=cmin, cont_min_pct=round(100 * cmin / len(R), 2),
                                 cont_argmin=fmt_int(cw)))
    with open(os.path.join(HERE, "between_run_scan.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # R1 reversal points, R2 reference values ---------------------------------------------
    summ = []
    for rule in RULES:
        for c, fr in CURVES:
            sub = [r for r in rows if r["rule"] == rule and r["crit"] == c and r["frame"] == fr]
            for T in (3, 10):
                flags = [r[f"loose_{T}"] > r[f"strict_{T}"] for r in sub]
                if any(flags):
                    i = flags.index(True)
                    stays = all(flags[i:])
                    r = sub[i]
                    summ.append(dict(kind="reversal", rule=rule, crit=c, frame=fr, threshold=T,
                                     tau_log10=r["tau_log10"], strict=r[f"strict_{T}"], loose=r[f"loose_{T}"],
                                     stays_reversed=stays, cont_min="", cont_min_pct="", cont_argmin=""))
                else:
                    summ.append(dict(kind="reversal", rule=rule, crit=c, frame=fr, threshold=T,
                                     tau_log10=">0.600", strict="", loose="", stays_reversed="",
                                     cont_min="", cont_min_pct="", cont_argmin=""))
            for tau in REF:
                r = next(x for x in sub if x["tau_log10"] == f"{tau:.3f}")
                for T in (3, 10):
                    summ.append(dict(kind="reference", rule=rule, crit=c, frame=fr, threshold=T,
                                     tau_log10=r["tau_log10"], strict=r[f"strict_{T}"], loose=r[f"loose_{T}"],
                                     stays_reversed="", cont_min=r["cont_min"], cont_min_pct=r["cont_min_pct"],
                                     cont_argmin=r["cont_argmin"]))
    with open(os.path.join(HERE, "between_run_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summ[0].keys()))
        w.writeheader()
        w.writerows(summ)

    print(f"{'rule':<6}{'crit':<8}{'fr':<3}{'T':>3}  {'reversal tau*':>13}  {'S/L at tau*':>11}  stays")
    for s in summ:
        if s["kind"] == "reversal":
            print(f"{s['rule']:<6}{s['crit']:<8}{s['frame']:<3}{s['threshold']:>3}  {s['tau_log10']:>13}  "
                  f"{str(s['strict'])+'/'+str(s['loose']):>11}  {s['stays_reversed']}")
    print()
    print(f"{'rule':<6}{'crit':<8}{'fr':<3}{'tau':>6}{'T':>4}  {'S/L':>9}  cont_min (%)  interval")
    for s in summ:
        if s["kind"] == "reference":
            print(f"{s['rule']:<6}{s['crit']:<8}{s['frame']:<3}{s['tau_log10']:>6}{s['threshold']:>4}  "
                  f"{str(s['strict'])+'/'+str(s['loose']):>9}  {s['cont_min']:>4} ({s['cont_min_pct']})  {s['cont_argmin']}")


if __name__ == "__main__":
    main()

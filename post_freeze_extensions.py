"""
O-12 post-freeze extensions (deviations 30-33, added 2026-12-27)
================================================================
None of these analyses is in the frozen protocol. They reuse its pairing rules,
its MDR formula and its exact-rational ratios (compute_mdr_curve.py, after the
2026-12-27 erratum) and add:

  N1  conditional denominators: of the comparisons a fixed rule calls unselective
      (R < T), how many clear their own MDR; of those it calls selective, how many
      do not.                                         -> ext_denominators.csv
  N3  the order criterion: a single threshold can reproduce every per-pair verdict
      only if max{R : R < MDR} < min{R : R >= MDR}; plus the minimum disagreement
      over a continuous threshold on [1.5, 10].       -> ext_order_criterion.csv
  N4  pair-level coverage of the audit.               -> ext_coverage.csv
  C1  direction under non-negative correlated error: over-strict counts cannot
      fall and over-permissive counts cannot rise as r grows (checked on a fine
      grid and under random per-pair r).               -> ext_direction_bound.csv
  C2  'resolvable' versus 'supported to exceed T' (P-sig only): the interval
      [R/MDR, R*MDR] is the 95% interval for the ratio under the model, because
      MDR = exp(t_0.975,2 * SE_log).                   -> ext_practical_threshold.csv
  C3  analytic expectation of the permutation null: with q_i = #{j: M_j <= R_i}/N,
      E[S(T)] = sum_{R_i<T} q_i and E[L(T)] = sum_{R_i>=T} (1 - q_i), exactly, by
      linearity of expectation over a uniform random permutation.
                                                       -> ext_analytic_null.csv
No network, no GPU. numpy only (seeded for the random per-pair r check).
"""
import csv, math, os, itertools, statistics as st
from fractions import Fraction as F
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compute_mdr_curve as cmc  # noqa: E402
LAM, N = cmc.LAMBDAS, cmc.N
GRID = [i / 4 for i in range(6, 41)]
CURVES = [(c, f) for c in ("P-sig", "P-power") for f in ("A", "B")]
SEED = 20261227


def recs(cells, frame, lam):
    """Same pairs, ratios and MDRs as compute_mdr_curve.records(), plus s1, s2 and labels."""
    out = []
    for ka, kb in cmc.pairs(cells, frame):
        c1, c2 = cells[ka], cells[kb]
        if c1["sd"] is None or c2["sd"] is None:
            continue
        hi, lo = (c1, c2) if c1["ic"] >= c2["ic"] else (c2, c1)
        R = float(F(hi["ic_s"]) / F(lo["ic_s"]))
        s1, s2 = c1["sd"] / c1["ic"], c2["sd"] / c2["ic"]
        sp = math.sqrt((s1 * s1 + s2 * s2) / 2)
        M = math.exp(lam * sp * math.sqrt(2 / N))          # identical expression to cmc.records
        out.append(dict(a="|".join(ka), b="|".join(kb), R=R, M=M, s1=s1, s2=s2))
    return out


def counts(R, M, T):
    S = int(np.sum((R < T) & (R >= M)))
    L = int(np.sum((R >= T) & (R < M)))
    return S, L


def write(name, rows):
    with open(os.path.join(HERE, name), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)


def main():
    cells = cmc.load()
    data = {(c, f): recs(cells, f, LAM[c]) for c, f in CURVES}
    arr = {k: (np.array([r["R"] for r in v]), np.array([r["M"] for r in v])) for k, v in data.items()}

    # cross-check against the frozen per-pair files: same pairs, same order, same values
    for c in ("P-sig", "P-power"):
        with open(os.path.join(HERE, f"mdr_per_pair_{c}.csv"), encoding="utf-8") as f:
            ref = list(csv.DictReader(f))
        mine = data[(c, "A")] + data[(c, "B")]
        assert len(ref) == len(mine)
        for x, y in zip(ref, mine):
            assert x["a"] == y["a"] and x["b"] == y["b"]
            assert float(x["ratio"]) == y["R"] and float(x["mdr"]) == y["M"], (x, y)

    # ---- N1 conditional denominators --------------------------------------------------
    rows = []
    for c, f in CURVES:
        R, M = arr[(c, f)]
        Dg = [sum(counts(R, M, T)) for T in GRID]
        best = [GRID[i] for i, d in enumerate(Dg) if d == min(Dg)]
        for T in sorted(set([3.0, 10.0] + best)):
            S, L = counts(R, M, T)
            nb, na = int(np.sum(R < T)), int(np.sum(R >= T))
            rows.append(dict(crit=c, frame=f, T=T, role=("best" if T in best else "") +
                             ("convention" if T in (3.0, 10.0) else ""),
                             n=len(R), n_resolvable=int(np.sum(R >= M)),
                             below_T=nb, below_T_resolvable=S,
                             share_below_T_resolvable=round(S / nb, 6) if nb else "",
                             at_or_above_T=na, at_or_above_T_unresolvable=L,
                             share_above_T_unresolvable=round(L / na, 6) if na else "",
                             over_strict=S, over_permissive=L,
                             over_strict_share_of_disagreements=round(S / (S + L), 6) if S + L else ""))
    write("ext_denominators.csv", rows)

    # ---- N3 order criterion and continuous minimum --------------------------------------
    rows = []
    for c, f in CURVES:
        v = data[(c, f)]
        unres = [r for r in v if r["R"] < r["M"]]
        res = [r for r in v if r["R"] >= r["M"]]
        mu = max(unres, key=lambda r: r["R"]); mr = min(res, key=lambda r: r["R"])
        R, M = arr[(c, f)]
        # D(T) is constant on (r_{k-1}, r_k] for sorted distinct ratios r_k; evaluate at each piece.
        cuts = sorted(set(R.tolist()))
        pieces = []                     # (lo_open, hi_closed, D)
        edges = [-math.inf] + cuts + [math.inf]
        for lo, hi in zip(edges[:-1], edges[1:]):
            T = hi if math.isfinite(hi) else lo + 1.0
            if hi < 1.5 or lo >= 10:     # restrict to pieces meeting [1.5, 10]
                continue
            pieces.append((lo, hi, sum(counts(R, M, T))))
        dmin = min(p[2] for p in pieces)
        best = [p for p in pieces if p[2] == dmin]
        rows.append(dict(crit=c, frame=f, n=len(R),
                         max_unresolvable_ratio=round(mu["R"], 6), max_unres_pair=f'{mu["a"]} / {mu["b"]}',
                         max_unres_mdr=round(mu["M"], 6),
                         min_resolvable_ratio=round(mr["R"], 6), min_res_pair=f'{mr["a"]} / {mr["b"]}',
                         min_res_mdr=round(mr["M"], 6),
                         perfect_threshold_possible=mu["R"] < mr["R"],
                         grid_min_disagreements=min(sum(counts(R, M, T)) for T in GRID),
                         continuous_min_disagreements=dmin,
                         continuous_min_intervals="; ".join(f"({max(lo, 1.5) if lo < 1.5 else lo:.6f}, {min(hi, 10):.6f}]"
                                                            for lo, hi, _ in best)))
    write("ext_order_criterion.csv", rows)

    # ---- N4 pair-level coverage ----------------------------------------------------------
    ligs = sorted({k[0] for k in cells}); ints = sorted({k[1] for k in cells})
    rows = []
    for f, outer, inner in (("A", ligs, ints), ("B", ints, ligs)):
        tally = {0: 0, 1: 0, 2: 0}
        for o in outer:
            for x, y in itertools.combinations(inner, 2):
                ka, kb = ((o, x), (o, y)) if f == "A" else ((x, o), (y, o))
                tally[cells[ka]["cens"] + cells[kb]["cens"]] += 1
        tot = sum(tally.values())
        rows.append(dict(frame=f, candidate_comparisons=tot, both_finite=tally[0],
                         one_censored=tally[1], both_censored=tally[2],
                         share_both_finite=round(tally[0] / tot, 6)))
    write("ext_coverage.csv", rows)

    # ---- C1 direction under non-negative correlated error ---------------------------------
    rgrid = np.round(np.arange(0, 0.7001, 0.001), 3)
    rng = np.random.default_rng(SEED)
    rows = []
    for c, f in CURVES:
        v = data[(c, f)]
        R = np.array([r["R"] for r in v]); s1 = np.array([r["s1"] for r in v]); s2 = np.array([r["s2"] for r in v])
        def mdr_at(r):
            return np.exp(LAM[c] * np.sqrt((s1 * s1 + s2 * s2 - 2 * r * s1 * s2) / N))
        Sx = np.zeros((rgrid.size, len(GRID)), int); Lx = np.zeros_like(Sx)
        for i, r in enumerate(rgrid):
            Mr = mdr_at(r)
            for j, T in enumerate(GRID):
                Sx[i, j], Lx[i, j] = counts(R, Mr, T)
        S0 = np.array([counts(R, arr[(c, f)][1], T)[0] for T in GRID])
        L0 = np.array([counts(R, arr[(c, f)][1], T)[1] for T in GRID])
        assert (Sx[0] == S0).all() and (Lx[0] == L0).all()   # r = 0 reproduces the main curves
        s_viol = int(np.sum(np.diff(Sx, axis=0) < 0)); l_viol = int(np.sum(np.diff(Lx, axis=0) > 0))
        Dx = Sx + Lx
        d_nonmono = [(GRID[j], float(rgrid[i + 1]), int(Dx[i, j]), int(Dx[i + 1, j]))
                     for j in range(len(GRID)) for i in range(rgrid.size - 1) if Dx[i + 1, j] < Dx[i, j]]
        # random per-pair r in [0, 0.659]: 1,000 draws
        rand_viol = 0
        for _ in range(1000):
            rv = rng.uniform(0, 0.659, R.size)
            Mr = mdr_at(rv)
            for j, T in enumerate(GRID):
                S, L = counts(R, Mr, T)
                rand_viol += int(S < S0[j]) + int(L > L0[j])
        for T in (3.0, 10.0):
            j = GRID.index(T)
            rows.append(dict(crit=c, frame=f, T=T, over_strict_r0=int(S0[j]), over_permissive_r0=int(L0[j]),
                             over_strict_share_r0=round(S0[j] / (S0[j] + L0[j]), 6) if S0[j] + L0[j] else "",
                             grid_points=int(rgrid.size), S_decreases_on_grid=s_viol, L_increases_on_grid=l_viol,
                             random_per_pair_r_violations=rand_viol,
                             total_falls_on_grid_any_T=len(d_nonmono),
                             first_total_fall=(f"T={d_nonmono[0][0]} r={d_nonmono[0][1]} {d_nonmono[0][2]}->{d_nonmono[0][3]}"
                                               if d_nonmono else ""),
                             # 2026-12-27: also record the first fall at this threshold itself,
                             # with the over-strict / over-permissive split on both sides of the step
                             first_total_fall_at_T=next((f"r={float(rgrid[i + 1])} {int(Dx[i, j])}->{int(Dx[i + 1, j])} "
                                                         f"(S {int(Sx[i, j])}->{int(Sx[i + 1, j])}, L {int(Lx[i, j])}->{int(Lx[i + 1, j])})"
                                                         for i in range(rgrid.size - 1) if Dx[i + 1, j] < Dx[i, j]), "none"),
                             total_at_r0659=int(Dx[list(rgrid).index(0.659), j])))
    write("ext_direction_bound.csv", rows)

    # ---- C2 resolvable versus supported to exceed T (P-sig only) ---------------------------
    rows = []
    for f in ("A", "B"):
        R, M = arr[("P-sig", f)]
        lo, hi = R / M, R * M
        for T in (3.0, 10.0):
            ge, lt = R >= T, R < T
            rows.append(dict(crit="P-sig", frame=f, T=T, n=len(R),
                             R_ge_T=int(ge.sum()),
                             R_ge_T_lower_ge_T=int(np.sum(ge & (lo >= T))),
                             R_ge_T_interval_spans_T=int(np.sum(ge & (lo < T))),
                             R_lt_T=int(lt.sum()),
                             R_lt_T_upper_lt_T=int(np.sum(lt & (hi < T))),
                             R_lt_T_interval_spans_T=int(np.sum(lt & (hi >= T))),
                             R_lt_T_resolvable=int(np.sum(lt & (R >= M))),
                             R_lt_T_resolvable_and_upper_lt_T=int(np.sum(lt & (R >= M) & (hi < T)))))
    write("ext_practical_threshold.csv", rows)

    # ---- C3 analytic expectation of the permutation null -----------------------------------
    rows = []
    for c, f in CURVES:
        R, M = arr[(c, f)]
        n = R.size
        Ms = np.sort(M)
        q = np.searchsorted(Ms, R, side="right") / n          # #{M_j <= R_i} / n
        with open(os.path.join(HERE, f"null_band_{c}_{f}.csv"), encoding="utf-8") as fh:
            band = {float(r["threshold"]): r for r in csv.DictReader(fh)}
        for T in GRID:
            ES = float(np.sum(q[R < T])); EL = float(np.sum(1 - q[R >= T]))
            b = band[T]
            sd_approx = (float(b["null_p97.5"]) - float(b["null_p2.5"])) / 3.92
            rows.append(dict(crit=c, frame=f, T=T, n=n,
                             E_over_strict=round(ES, 6), E_over_permissive=round(EL, 6),
                             E_rate=round((ES + EL) / n, 6), simulated_null_mean=float(b["null_mean"]),
                             diff=round((ES + EL) / n - float(b["null_mean"]), 6),
                             mc_se_approx=round(sd_approx / math.sqrt(20000), 6),
                             pairs_with_MDR_above_T=int(np.sum(M > T)),
                             median_MDR=round(float(np.median(M)), 6),
                             share_q_below_half=round(float(np.mean(q < 0.5)), 6)))
    write("ext_analytic_null.csv", rows)
    print("✅ post_freeze_extensions: six result files written")


if __name__ == "__main__":
    main()

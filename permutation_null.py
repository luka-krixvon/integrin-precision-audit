#!/usr/bin/env python3
"""
O-12 §8.1 虛無分布（E3′）—— 凍結後執行的事前檢定
==================================================
協定來源：PROTOCOL.md v2 §8.1，凍結於 2026-12-24（SHA-256 見 PROTOCOL.sha256）
規格逐字：「在配對之間隨機置換每個配對的 MDR，保留 MDR 與觀測比值兩者的邊際分布，
          重算全部四條曲線（非單點），20,000 次，種子 20261224。
          檢定對象：曲線最低點的位置與深度、最低點是否仍落在 MDR 中位數附近（結論 2）、
          以及過鬆歸零位置的存在性（結論 3）。」

虛無假設：配對層級上 ratio 與 MDR 無關聯（兩者的邊際分布不變，只打散配對）。
置換保留：ratio 向量原封不動；MDR 向量整體重排。

四個檢定量（每條曲線各算一次）：
  D  深度     = min_T 誤判率
  L  位置     = argmin_T 誤判率（有並列時取最小的 T）
  M  中位距離 = |L − median(MDR)|          → 結論 2
  Z  過鬆歸零 = 最小的 T 使 過鬆(T) = 0     → 結論 3（無解記為 +inf）
單尾 p 一律為 P(虛無值 ≤ 觀測值)，即「觀測值是否比隨機更極端地小」。

輸入：mdr_per_pair_P-sig.csv / mdr_per_pair_P-power.csv（均在凍結範圍內）
輸出：null_summary.csv、null_band_<crit>_<frame>.csv
"""
import csv, math, sys, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261224
THRESHOLDS = np.array([i / 4 for i in range(6, 41)])      # 1.5 … 10.0，35 點，與凍結曲線相同


def load(crit):
    out = {}
    with open(os.path.join(HERE, f"mdr_per_pair_{crit}.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            out.setdefault(r["frame"], []).append((float(r["ratio"]), float(r["mdr"])))
    return {k: (np.array([x[0] for x in v]), np.array([x[1] for x in v]))
            for k, v in out.items()}


def curve(ratio_sorted, cum_prefix, k_of_T, n, total_A):
    """回傳 (誤判數, 過嚴, 過鬆) 三個長度 35 的向量。"""
    strict = cum_prefix[k_of_T]                       # A 且 ratio < T
    loose = (n - k_of_T) - (total_A - cum_prefix[k_of_T])  # 非A 且 ratio >= T
    return strict + loose, strict, loose


def stats(mis, loose, n, med_mdr):
    rate = mis / n
    i = int(np.argmin(rate))                          # 並列取最小 T
    D = float(rate[i]); L = float(THRESHOLDS[i])
    M = abs(L - med_mdr)
    z = np.flatnonzero(loose == 0)
    Z = float(THRESHOLDS[z[0]]) if z.size else math.inf
    return D, L, M, Z


def run(crit, frame, ratio, mdr, n_perm):
    n = ratio.size
    order = np.argsort(ratio, kind="stable")
    ratio_s = ratio[order]
    k_of_T = np.searchsorted(ratio_s, THRESHOLDS, side="left")   # #{ratio < T}
    med = float(np.median(mdr))

    def one(m):
        A = (ratio >= m)[order]
        cum = np.concatenate(([0], np.cumsum(A)))
        mis, strict, loose = curve(ratio_s, cum, k_of_T, n, int(A.sum()))
        return mis, loose

    obs_mis, obs_loose = one(mdr)
    obs = stats(obs_mis, obs_loose, n, med)

    rng = np.random.default_rng(SEED)
    nullD = np.empty(n_perm); nullL = np.empty(n_perm)
    nullM = np.empty(n_perm); nullZ = np.empty(n_perm)
    band = np.empty((n_perm, THRESHOLDS.size))
    for t in range(n_perm):
        mis, loose = one(rng.permutation(mdr))
        band[t] = mis / n
        nullD[t], nullL[t], nullM[t], nullZ[t] = stats(mis, loose, n, med)

    p = lambda null, o: float((np.sum(null <= o) + 1) / (n_perm + 1))   # 加一修正
    return dict(crit=crit, frame=frame, n=n, med_mdr=med,
                obs_D=obs[0], obs_L=obs[1], obs_M=obs[2], obs_Z=obs[3],
                null_D_mean=float(nullD.mean()), null_D_lo=float(np.percentile(nullD, 2.5)),
                null_D_hi=float(np.percentile(nullD, 97.5)),
                null_L_mean=float(nullL.mean()), null_M_mean=float(nullM.mean()),
                null_Z_median=float(np.median(nullZ[np.isfinite(nullZ)])) if np.isfinite(nullZ).any() else math.inf,
                null_Z_inf_frac=float(np.mean(~np.isfinite(nullZ))),
                p_D=p(nullD, obs[0]), p_M=p(nullM, obs[2]), p_Z=p(nullZ, obs[3])), band, obs_mis / n


def main(n_perm):
    rows = []
    for crit in ("P-sig", "P-power"):
        data = load(crit)
        for frame in ("A", "B"):
            ratio, mdr = data[frame]
            res, band, obs_rate = run(crit, frame, ratio, mdr, n_perm)
            rows.append(res)
            with open(os.path.join(HERE, f"null_band_{crit}_{frame}.csv"), "w",
                      newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["threshold", "observed", "null_mean", "null_p2.5", "null_p97.5", "obs_outside_band"])
                for i, T in enumerate(THRESHOLDS):
                    lo = np.percentile(band[:, i], 2.5); hi = np.percentile(band[:, i], 97.5)
                    w.writerow([f"{T:g}", f"{obs_rate[i]:.5f}", f"{band[:,i].mean():.5f}",
                                f"{lo:.5f}", f"{hi:.5f}",
                                "yes" if (obs_rate[i] < lo or obs_rate[i] > hi) else "no"])
            print(f"  {crit:8s} {frame}: 觀測深度 {res['obs_D']*100:.1f}% @ {res['obs_L']:g}x | "
                  f"虛無深度 {res['null_D_mean']*100:.1f}% "
                  f"[{res['null_D_lo']*100:.1f}–{res['null_D_hi']*100:.1f}] | "
                  f"p_D={res['p_D']:.4f} p_M={res['p_M']:.4f} p_Z={res['p_Z']:.4f}")
    with open(os.path.join(HERE, "null_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"\nnumpy {np.__version__} | Generator PCG64 | seed {SEED} | n_perm {n_perm}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 20000)

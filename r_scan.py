#!/usr/bin/env python3
"""
r 掃描：相關誤差下的誤判率-門檻曲線
=====================================
🔴 **凍結後新增的分析，不在 PROTOCOL §9 之內。** 見 DEVIATIONS.md 第 7 筆。
動機：Nael & Elokely 2026（bioRxiv 10.64898/2026.08.18.745649）證明同篇報告的
配對親和力誤差相關（實測 r = 0.659 / 0.633）。Kapp 整張表為單一文獻。

推導（r=0 時必須完全重現凍結主線）：
  凍結式  ln(MDR) = λ · √((σ1²+σ2²)/2) · √(2/n) = λ · √((σ1²+σ2²)/n)
  一般式  ln(MDR) = λ · √((σ1² + σ2² − 2·r·σ1·σ2)/n)
  σ ≈ CV（近似式，PROTOCOL §8.1 慣例）；n = 2
"""
import csv, math, os
from fractions import Fraction as _F
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
T = [i / 4 for i in range(6, 41)]
LAM = {"P-sig": 4.3027, "P-power": 5.6535}
N = 2
R_VALUES = [0.0, 0.3, 0.633, 0.659]


def load():
    cells = {}
    with open(SRC, encoding="utf-8") as f:
        for row in csv.DictReader([l for l in f if not l.startswith("#")]):
            sd = row["sd_nM"].strip()
            if row["censored"] != "0" or sd in ("", "NA", "nan"):
                continue
            cells[(row["ligand"], row["integrin"])] = (float(row["ic50_nM"]), float(sd),
                                                       row["ic50_nM"].strip())
    return cells


def pairs(cells, frame):
    ligs = sorted({k[0] for k in cells}); ints = sorted({k[1] for k in cells})
    out = []
    outer, inner = (ligs, ints) if frame == "A" else (ints, ligs)
    for a in outer:
        av = [b for b in inner if ((a, b) if frame == "A" else (b, a)) in cells]
        for i in range(len(av)):
            for j in range(i + 1, len(av)):
                k1 = (a, av[i]) if frame == "A" else (av[i], a)
                k2 = (a, av[j]) if frame == "A" else (av[j], a)
                out.append((k1, k2))
    return out


def build(cells, pr, lam, r):
    ratio, mdr = [], []
    for k1, k2 in pr:
        ic1, sd1, s1_s = cells[k1]; ic2, sd2, s2_s = cells[k2]
        s1, s2 = sd1 / ic1, sd2 / ic2                      # σ ≈ CV
        var = (s1 * s1 + s2 * s2 - 2 * r * s1 * s2) / N
        var = max(var, 0.0)
        _hi, _lo = (s1_s, s2_s) if ic1 >= ic2 else (s2_s, s1_s)
        ratio.append(float(_F(_hi) / _F(_lo)))  # 勘誤 2026-12-27：改用精確有理數比值，避免門檻邊界錯分
        mdr.append(math.exp(lam * math.sqrt(var)))
    return ratio, mdr


def curve(ratio, mdr):
    n = len(ratio); res = []
    for t in T:
        strict = sum(1 for x, m in zip(ratio, mdr) if x >= m and x < t)
        loose = sum(1 for x, m in zip(ratio, mdr) if x < m and x >= t)
        res.append((t, strict, loose, (strict + loose) / n * 100))
    return res


def main():
    cells = load()
    rows = []
    for crit, lam in LAM.items():
        for frame in ("A", "B"):
            pr = pairs(cells, frame)
            for r in R_VALUES:
                ratio, mdr = build(cells, pr, lam, r)
                c = curve(ratio, mdr)
                lo = min(c, key=lambda x: x[3])
                at = lambda t: next(x for x in c if abs(x[0] - t) < 1e-9)
                srt = sorted(mdr)
                med = srt[len(srt) // 2] if len(srt) % 2 else (srt[len(srt)//2-1]+srt[len(srt)//2])/2
                spread = math.log(srt[int(.9*len(srt))]) - math.log(srt[int(.1*len(srt))])
                rows.append(dict(crit=crit, frame=frame, r=r, n=len(ratio),
                                 mdr_median=round(med, 4), logMDR_p10_p90=round(spread, 4),
                                 depth=round(lo[3], 2), argmin=lo[0],
                                 rate_3x=round(at(3.0)[3], 2), strict_3x=at(3.0)[1], loose_3x=at(3.0)[2],
                                 rate_10x=round(at(10.0)[3], 2)))
    # 延伸範圍診斷：凍結範圍下界 1.5× 可能截斷最低點，故另以 1.05×–10×（步長 0.05）重算一次
    T_EXT = [round(1.00 + 0.05 * i, 2) for i in range(1, 181)]
    ext_rows = []
    for crit, lam in LAM.items():
        for frame in ("A", "B"):
            pr = pairs(cells, frame)
            for r in R_VALUES:
                ratio, mdr = build(cells, pr, lam, r)
                g = []
                for t in T_EXT:
                    st = sum(1 for x, m in zip(ratio, mdr) if x >= m and x < t)
                    lo_ = sum(1 for x, m in zip(ratio, mdr) if x < m and x >= t)
                    g.append((t, (st + lo_) / len(ratio) * 100))
                b = min(g, key=lambda x: x[1])
                ext_rows.append(dict(crit=crit, frame=frame, r=r,
                                     depth_ext=round(b[1], 2), argmin_ext=b[0]))
    with open(os.path.join(HERE, "r_scan_extended.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ext_rows[0].keys())); w.writeheader(); w.writerows(ext_rows)

    with open(os.path.join(HERE, "r_scan_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

    print(f"{'判準':<9}{'框':<3}{'r':>6}{'MDR中位':>9}{'log離散':>9}{'深度%':>8}{'位置':>7}{'3x%':>8}{'嚴/鬆@3x':>10}{'10x%':>8}")
    for d in rows:
        print(f"{d['crit']:<9}{d['frame']:<3}{d['r']:>6}{d['mdr_median']:>9.3f}{d['logMDR_p10_p90']:>9.3f}"
              f"{d['depth']:>8.2f}{d['argmin']:>7g}{d['rate_3x']:>8.2f}"
              f"{str(d['strict_3x'])+'/'+str(d['loose_3x']):>10}{d['rate_10x']:>8.2f}")


if __name__ == "__main__":
    main()

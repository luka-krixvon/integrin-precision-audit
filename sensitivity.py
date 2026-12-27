#!/usr/bin/env python3
"""
O-12 §9 預先指定的敏感度分析（a–h）
=====================================
協定來源：PROTOCOL.md v2 §9，凍結於 2026-12-24（SHA-256 見 PROTOCOL.sha256）
本程式為凍結後新增，不在凍結雜湊內。

| 項 | 內容 | 對主要終點（誤判率-門檻曲線）適用？ |
|----|------|--------------------------------|
| a  | ± 讀為 SEM（全部 MDR × √2）        | ✅ 適用 |
| b  | n = 3 的假想情形（df=4 重解 λ）      | ✅ 適用 |
| c  | 1,000 次 bootstrap，以配體為重抽單位 | ✅ 適用 |
| d  | 納入 F-C（單側設限）vs 僅 F-A        | ❌ 不適用：設限格 89 個全部無 sd，MDR 無法計算 |
| e  | 只用 Table 1（29×6）vs 全表（34×6）  | ✅ 適用 |
| f  | 兩套 λ 判準                        | — 已升為主線（§8.1 本來就報兩套） |
| g  | 四種平手慣例（§7）                   | ❌ 影響為零：F-A 真並列 0；F-B 4 對比值皆 = 1.0，兩種判定一致 |
| h  | σ_log 用精確式 √(ln(1+CV²))         | ✅ 適用 |

主線（供對照）：σ_log ≈ CV、RMS 併合、n = 2、λ 兩套。
頭條判準為 P-sig（§5.1）。
"""
import csv, math, os, sys
from fractions import Fraction as _F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
T = np.array([i / 4 for i in range(6, 41)])          # 1.5 … 10.0，35 點
SEED = 20261224
LAM = {  # (判準, n) -> λ    n=2: df=2;  n=3: df=4（§5.0 明記，沿用 n=2 的 λ 是錯的）
    ("P-sig", 2): 4.3027, ("P-power", 2): 5.6535,
    ("P-sig", 3): 2.7764, ("P-power", 3): 3.7611,
}


def load():
    cells = {}
    with open(SRC, encoding="utf-8") as f:
        for r in csv.DictReader([l for l in f if not l.startswith("#")]):
            try: ic = float(r["ic50_nM"])
            except ValueError: continue
            sd = r["sd_nM"].strip()
            cells[(r["ligand"], r["integrin"])] = dict(
                ic=ic, ic_s=r["ic50_nM"].strip(),
                sd=float(sd) if sd not in ("", "NA", "nan") else None,
                cens=int(r["censored"]), table=r["table"])
    return cells


def pair_list(cells, frame, ligands=None):
    """回傳 [(key_a, key_b), ...]，只取兩格皆非設限者。"""
    ligs = sorted({k[0] for k in cells}) if ligands is None else ligands
    ints = sorted({k[1] for k in cells})
    out = []
    if frame == "A":
        for L in ligs:
            av = [i for i in ints if (L, i) in cells and cells[(L, i)]["cens"] == 0]
            for i in range(len(av)):
                for j in range(i + 1, len(av)):
                    out.append(((L, av[i]), (L, av[j])))
    else:
        for I in ints:
            av = [l for l in ligs if (l, I) in cells and cells[(l, I)]["cens"] == 0]
            for i in range(len(av)):
                for j in range(i + 1, len(av)):
                    out.append(((av[i], I), (av[j], I)))
    return out


def arrays(cells, pairs, crit, n, sigma="approx", sem=False):
    lam = LAM[(crit, n)]
    ratio, mdr = [], []
    for ka, kb in pairs:
        c1, c2 = cells[ka], cells[kb]
        if c1["sd"] is None or c2["sd"] is None: continue
        cv1, cv2 = c1["sd"] / c1["ic"], c2["sd"] / c2["ic"]
        if sem:                      # §9a：± 讀為 SEM → sd = sem*√n → CV 放大 √n
            cv1 *= math.sqrt(n); cv2 *= math.sqrt(n)
        if sigma == "exact":         # §9h
            s1 = math.sqrt(math.log(1 + cv1 ** 2)); s2 = math.sqrt(math.log(1 + cv2 ** 2))
        else:
            s1, s2 = cv1, cv2
        sp = math.sqrt((s1 * s1 + s2 * s2) / 2)
        _hi, _lo = (c1, c2) if c1["ic"] >= c2["ic"] else (c2, c1)
        ratio.append(float(_F(_hi["ic_s"]) / _F(_lo["ic_s"])))  # 勘誤 2026-12-27：改用精確有理數比值，避免門檻邊界錯分
        mdr.append(math.exp(lam * sp * math.sqrt(2 / n)))
    return np.array(ratio), np.array(mdr)


def curve(ratio, mdr):
    """回傳 (rate 35向量, strict, loose)。"""
    A = ratio >= mdr
    rate, strict, loose = [], [], []
    for t in T:
        s = int(np.sum(A & (ratio < t))); l = int(np.sum(~A & (ratio >= t)))
        strict.append(s); loose.append(l); rate.append((s + l) / ratio.size)
    return np.array(rate), np.array(strict), np.array(loose)


def summarise(rate):
    i = int(np.argmin(rate))
    at = lambda t: float(rate[int(np.flatnonzero(np.isclose(T, t))[0])])
    return dict(D=float(rate[i]), L=float(T[i]), r3=at(3.0), r10=at(10.0))


def main():
    cells = load()
    t1_ligs = sorted({k[0] for k, v in cells.items() if v["table"] == "1"})
    out = []

    def add(tag, crit, frame, ratio, mdr):
        if ratio.size == 0: return
        rate, _, _ = curve(ratio, mdr)
        s = summarise(rate)
        out.append(dict(variant=tag, crit=crit, frame=frame, n=int(ratio.size),
                        mdr_median=round(float(np.median(mdr)), 4),
                        D=round(s["D"] * 100, 2), L=s["L"],
                        rate_3x=round(s["r3"] * 100, 2), rate_10x=round(s["r10"] * 100, 2)))

    VARIANTS = [
        ("主線",            dict(n=2, sigma="approx", sem=False, ligs=None)),
        ("a · SEM 讀法",     dict(n=2, sigma="approx", sem=True,  ligs=None)),
        ("b · n=3 假想",     dict(n=3, sigma="approx", sem=False, ligs=None)),
        ("e · 只用 Table 1", dict(n=2, sigma="approx", sem=False, ligs=t1_ligs)),
        ("h · 精確 σ",       dict(n=2, sigma="exact",  sem=False, ligs=None)),
    ]
    for tag, cfg in VARIANTS:
        for crit in ("P-sig", "P-power"):
            for frame in ("A", "B"):
                pairs = pair_list(cells, frame, cfg["ligs"])
                r, m = arrays(cells, pairs, crit, cfg["n"], cfg["sigma"], cfg["sem"])
                add(tag, crit, frame, r, m)

    # ---- c：以配體為重抽單位的 bootstrap ----
    rng = np.random.default_rng(SEED)
    ligs_all = sorted({k[0] for k in cells})
    boot = {}
    for crit in ("P-sig", "P-power"):
        for frame in ("A", "B"):
            Ds, Ls = [], []
            for _ in range(1000):
                pick = list(rng.choice(ligs_all, size=len(ligs_all), replace=True))
                if frame == "A":
                    pairs = []
                    for L in pick:
                        pairs += pair_list(cells, "A", [L])
                else:
                    pairs = []
                    ints = sorted({k[1] for k in cells})
                    for I in ints:
                        av = [(l, idx) for idx, l in enumerate(pick)
                              if (l, I) in cells and cells[(l, I)]["cens"] == 0]
                        for i in range(len(av)):
                            for j in range(i + 1, len(av)):
                                if av[i][0] == av[j][0]:   # 同一原始配體的複本，排除自我配對
                                    continue
                                pairs.append(((av[i][0], I), (av[j][0], I)))
                r, m = arrays(cells, pairs, crit, 2)
                if r.size == 0: continue
                rate, _, _ = curve(r, m); s = summarise(rate)
                Ds.append(s["D"] * 100); Ls.append(s["L"])
            boot[(crit, frame)] = (np.percentile(Ds, 2.5), np.percentile(Ds, 97.5),
                                   np.percentile(Ls, 2.5), np.percentile(Ls, 97.5), len(Ds))

    with open(os.path.join(HERE, "sensitivity_summary.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
    with open(os.path.join(HERE, "sensitivity_bootstrap.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["crit", "frame", "D_lo", "D_hi", "L_lo", "L_hi", "n_reps"])
        for (c, fr), v in boot.items(): w.writerow([c, fr, f"{v[0]:.2f}", f"{v[1]:.2f}", f"{v[2]:g}", f"{v[3]:g}", v[4]])

    print(f"{'變體':<16}{'判準':<9}{'框':<3}{'n':>6}{'MDR中位':>9}{'深度%':>8}{'位置':>7}{'3x%':>8}{'10x%':>8}")
    for r in out:
        print(f"{r['variant']:<16}{r['crit']:<9}{r['frame']:<3}{r['n']:>6}{r['mdr_median']:>9.3f}"
              f"{r['D']:>8.2f}{r['L']:>7g}{r['rate_3x']:>8.2f}{r['rate_10x']:>8.2f}")
    print(f"\n=== c · bootstrap（1,000 次，以配體重抽，種子 {SEED}）===")
    for (c, fr), v in boot.items():
        print(f"  {c:8s} 框架{fr}: 深度 95% CI [{v[0]:.2f}, {v[1]:.2f}]%   最低點位置 95% CI [{v[2]:g}, {v[3]:g}]x")
    print(f"\nnumpy {np.__version__} | seed {SEED}")


if __name__ == "__main__":
    main()

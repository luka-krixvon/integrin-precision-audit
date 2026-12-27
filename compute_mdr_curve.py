#!/usr/bin/env python3
"""
O-12 主要終點：誤判率對門檻的曲線
=====================================
作者裁定 2026-12-24：主要終點由「單一門檻（3×）的誤判率」改為
「誤判率對門檻 2×–10× 的曲線」。理由見 ../22 §六、§7.1。

慣例（2026-12-24 以窮舉四種組合比對 05 的既有數字後釘死）：
  σ_log ≈ CV = sd/ic50           （近似式，非 √(ln(1+CV²))）
  σ_pooled = √((σ1² + σ2²)/2)    （RMS 併合，非 √(σ1²+σ2²)）
  MDR = exp(λ · σ_pooled · √(2/n)),  n = 2
  λ：P-sig 4.3027（＝t_crit，§5.1 指定為頭條）／P-power 5.6535（功效 0.8，併列）
此組合可完全重現 05 的：F-A 中位 2.31、最大 6.86、below 18.0%、誤判 9/161；
                      F-B below 26.3%、誤判 133/1267。
改用精確式 √(ln(1+CV²)) 會得到 F-A 中位 2.30、最大 6.48、17.4%、10/161
（敏感度，見 PROTOCOL §9a）。

輸入：kapp2017_IC50_matrix.csv（v2，2026-12-03 定稿，三份副本 md5 一致）
輸出：mdr_curve.csv、mdr_per_pair.csv
不需網路、不需 GPU、不需額外套件。
"""
import csv, math, itertools, statistics as st, os
from fractions import Fraction as _F

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
LAMBDAS = {"P-sig": 4.3027, "P-power": 5.6535}   # §5.1：頭條用 P-sig
N = 2

def load():
    cells = {}
    with open(SRC, encoding="utf-8") as f:
        for r in csv.DictReader([l for l in f if not l.startswith("#")]):
            try: ic = float(r["ic50_nM"])
            except ValueError: continue
            sd = r.get("sd_nM", "").strip()
            cells[(r["ligand"], r["integrin"])] = dict(
                ic=ic, ic_s=r["ic50_nM"].strip(),
                sd=float(sd) if sd not in ("", "NA", "nan") else None,
                cens=int(r["censored"]))
    return cells

def pairs(cells, frame):
    ligs = sorted({k[0] for k in cells}); ints = sorted({k[1] for k in cells}); out = []
    outer, inner = (ligs, ints) if frame == "A" else (ints, ligs)
    for o in outer:
        key = (lambda x: (o, x)) if frame == "A" else (lambda x: (x, o))
        av = [x for x in inner if key(x) in cells and cells[key(x)]["cens"] == 0]
        for a, b in itertools.combinations(sorted(av), 2):
            out.append((key(a), key(b)))
    return out

def records(cells, frame, LAM):
    out = []
    for ka, kb in pairs(cells, frame):
        c1, c2 = cells[ka], cells[kb]
        if c1["sd"] is None or c2["sd"] is None: continue
        _hi, _lo = (c1, c2) if c1["ic"] >= c2["ic"] else (c2, c1)
        ratio = float(_F(_hi["ic_s"]) / _F(_lo["ic_s"]))  # 勘誤 2026-12-27：改用精確有理數比值，避免門檻邊界錯分
        s1, s2 = c1["sd"] / c1["ic"], c2["sd"] / c2["ic"]
        sp = math.sqrt((s1 * s1 + s2 * s2) / 2)
        out.append(dict(frame=frame, a="|".join(ka), b="|".join(kb),
                        ratio=ratio, mdr=math.exp(LAM * sp * math.sqrt(2 / N))))
    return out

def main(crit="P-sig"):
    LAM = LAMBDAS[crit]
    cells = load()
    RA, RB = records(cells, "A", LAM), records(cells, "B", LAM)
    here = os.path.dirname(os.path.abspath(__file__))

    with open(os.path.join(here, f"mdr_per_pair_{crit}.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["frame", "a", "b", "ratio", "mdr"])
        w.writeheader()
        for r in RA + RB: w.writerow(r)

    rows = []
    # 範圍 1.5x-10x，步長 0.25：下界取在 MDR 中位數（P-sig 1.81-1.89）之下，
    # 確保最低點落在內部而非邊界，避免「範圍本身就是一個隱藏門檻」。
    for i in range(6, 41):
        T = i / 4; row = {"threshold": T}
        for tag, R in (("A", RA), ("B", RB)):
            strict = sum(1 for r in R if r["ratio"] < T and r["ratio"] >= r["mdr"])
            loose  = sum(1 for r in R if r["ratio"] >= T and r["ratio"] < r["mdr"])
            row[f"{tag}_n"] = len(R); row[f"{tag}_strict"] = strict
            row[f"{tag}_loose"] = loose; row[f"{tag}_rate"] = round(100*(strict+loose)/len(R), 1)
        rows.append(row)
    with open(os.path.join(here, f"mdr_curve_{crit}.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

    for tag, R in (("A", RA), ("B", RB)):
        m = [r["mdr"] for r in R]
        bst = min(rows, key=lambda x: x[f"{tag}_rate"])
        print(f"[{crit}] 框架 {tag}: n={len(R)}  MDR 中位 {st.median(m):.2f}  最大 {max(m):.2f}  "
              f"最佳門檻 {bst['threshold']:g}× (誤判 {bst[f'{tag}_rate']}%)  "
              f"3× {next(r for r in rows if r['threshold']==3)[f'{tag}_rate']}%  "
              f"10× {next(r for r in rows if r['threshold']==10)[f'{tag}_rate']}%")

if __name__ == "__main__":
    for c in ("P-sig", "P-power"):
        main(c)

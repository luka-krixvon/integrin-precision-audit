#!/usr/bin/env python3
"""翻轉集與 10× 過嚴集的重疊（2026-12-27 新增）。

補充資料 Table S8 先前以「人工一次性比對」給出交集 21 對、各有 31 對不在對方集合，
並在 S10 註明這三個數字不在任何結果檔內。本腳本把該比對寫成可重現的程式。

輸入：mdr_per_pair_P-sig.csv（框架 A）、kapp2017_IC50_matrix.csv、si_assay_conditions.csv
輸出：overlap_sets.csv
"""
import csv, os, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
PP = os.path.join(HERE, "mdr_per_pair_P-sig.csv")
SRC = os.path.join(HERE, "kapp2017_IC50_matrix.csv")
COND = os.path.join(HERE, "si_assay_conditions.csv")
T = 10.0

def cells_and_scale():
    with open(SRC, encoding="utf-8") as f:
        rows = [r for r in csv.DictReader([l for l in f if not l.startswith("#")])]
    cells = {}
    for r in rows:
        sd = r["sd_nM"].strip()
        if r["censored"] == "0" and sd not in ("", "NA", "nan"):
            cells[(r["ligand"], r["integrin"])] = float(r["ic50_nM"])
    cond = {r["subtype_key"]: r for r in csv.DictReader(open(COND, encoding="utf-8"))}
    decl = {k: float(v["internal_standard_reference_IC50_nM"]) for k, v in cond.items()}
    return cells, decl

def direction(cells, scale, lg, a, b):
    va, vb = cells[(lg, a)] / scale[a], cells[(lg, b)] / scale[b]
    return 0 if va == vb else (1 if va < vb else -1)

def main():
    cells, decl = cells_and_scale()
    one = {s: 1.0 for _, s in cells}
    ints = sorted({s for _, s in cells})
    rev = set()
    allA = set()
    for lg in sorted({l for l, _ in cells}):
        av = [s for s in ints if (lg, s) in cells]
        for a, b in itertools.combinations(av, 2):
            key = (lg, a, b)
            allA.add(key)
            if direction(cells, one, lg, a, b) != direction(cells, decl, lg, a, b):
                rev.add(key)
    strict = set()
    for r in csv.DictReader(open(PP, encoding="utf-8")):
        if r["frame"] != "A":
            continue
        la, sa = r["a"].split("|"); lb, sb = r["b"].split("|")
        assert la == lb
        key = (la, sa, sb) if (la, sa, sb) in allA else (la, sb, sa)
        ratio, mdr = float(r["ratio"]), float(r["mdr"])
        if ratio < T and ratio >= mdr:
            strict.add(key)
    inter = rev & strict
    rows = [("frame_A_pairs", len(allA)),
            ("reversal_raw_to_decl", len(rev)),
            ("over_strict_at_10x_P-sig", len(strict)),
            ("intersection", len(inter)),
            ("reversal_only", len(rev - strict)),
            ("over_strict_only", len(strict - rev))]
    with open(os.path.join(HERE, "overlap_sets.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["quantity", "value"]); w.writerows(rows)
    for k, v in rows:
        print(f"{k:28s} {v}")

if __name__ == "__main__":
    main()

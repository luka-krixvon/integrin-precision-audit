#!/usr/bin/env python3
"""
次要終點重算：量綱翻轉率 ＋ 720 排序窮舉天花板
================================================
🔴 **凍結後新增分析**，不在 `PROTOCOL §9` 之內。見 `DEVIATIONS.md`。
起因：`results_次要終點追查_20261224.md` —— 舊數字在工作區無任何產出可重現，
      且 32.3% 在兩處指兩件不同的事、分子分母都是 52/161。

定義來源（皆為專案既有文字，非本次發明）：
  三量綱   S-raw  = ic50_nM
           S-decl = ic50_nM / 宣告內標參考值[亞型]      (si_assay_conditions.csv)
           S-meas = ic50_nM / 該亞型內標化合物的實測 IC50 (矩陣自身)
  配對     同配體跨亞型，雙格皆非設限且有 sd（＝框架 A，n 應為 161）
  翻轉率   raw → decl 之間方向改變的比例      (`_工作區/P5_PROP_O-12.md:45`)
  虛無     配體標籤在亞型內隨機洗牌，保留各亞型邊際分布與量綱向量，20,000 次
  天花板   720 (=6!) 個亞型全排序窮舉，取方向一致比例的最大值 (`:46`)
  天花板虛無 161 個方向獨立隨機 ±1，取 720 排序最佳值，2,000 次
  核心子集 αvβ3 / αvβ5 的可解析比較        (`_工作區/P5_PROP_O-12.md:155`)
"""
import csv, os, itertools, random

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = HERE
SRC = os.path.join(BASE, "kapp2017_IC50_matrix.csv")
COND = os.path.join(BASE, "si_assay_conditions.csv")
SEED = 20261224
N_REV, N_CEIL = 20000, 2000

# PROTOCOL §6：內標化合物在自己所屬亞型的 S-meas 量綱上恆為 1.0。
# 那是**建構產物不是量測**，故下列 4 對在 S-meas 下必須排除；F-A 的 n 由 161 降為 157。
# （它們在數值上必然恰好相等，但排除的理由是建構產物，不是「碰巧平手」。）
EXCLUDE_SMEAS = {("Cilengitide", "avb3", "avb5"), ("Cilengitide", "avb3", "a5b1"),
                 ("Cilengitide", "avb5", "a5b1"), ("RTDLDSLRT", "avb6", "avb8")}
_key = lambda p: (p[0], *sorted(p[1:]))


def load():
    with open(SRC, encoding="utf-8") as f:
        rows = [r for r in csv.DictReader([l for l in f if not l.startswith("#")])]
    cells = {}
    for r in rows:
        sd = r["sd_nM"].strip()
        if r["censored"] == "0" and sd not in ("", "NA", "nan"):
            cells[(r["ligand"], r["integrin"])] = float(r["ic50_nM"])
    cond = {r["subtype_key"]: r for r in csv.DictReader(open(COND, encoding="utf-8"))}
    decl = {k: float(v["internal_standard_reference_IC50_nM"]) for k, v in cond.items()}
    std = {k: v["internal_standard"] for k, v in cond.items()}
    # 內標化合物在矩陣中的實測值（名稱大小寫在兩檔不同，逐一比對）
    lig = {l.lower(): l for l, _ in cells}
    meas = {}
    for k, name in std.items():
        hit = lig.get(name.lower())
        meas[k] = cells.get((hit, k)) if hit else None
    return cells, decl, std, meas


def pairs_A(cells):
    """同配體跨亞型，雙格皆有值。回傳 (ligand, s1, s2)。"""
    ints = sorted({s for _, s in cells})
    out = []
    for lg in sorted({l for l, _ in cells}):
        av = [s for s in ints if (lg, s) in cells]
        for a, b in itertools.combinations(av, 2):
            out.append((lg, a, b))
    return out


def direction(cells, scale, lg, a, b):
    """+1 表示配體在 a 的效價較高（IC50 較小）。0 表示恰好相等。"""
    va, vb = cells[(lg, a)] / scale[a], cells[(lg, b)] / scale[b]
    return 0 if va == vb else (1 if va < vb else -1)


def ceiling(dirs, ints):
    """720 排序窮舉：取方向一致比例的最大值。"""
    best = 0.0
    for perm in itertools.permutations(ints):
        rank = {s: i for i, s in enumerate(perm)}
        ok = sum(1 for (a, b), d in dirs.items()
                 if d != 0 and ((rank[a] < rank[b]) == (d == 1)))
        best = max(best, ok / len(dirs))
    return best


def main():
    cells, decl, std, meas = load()
    ints = sorted({s for _, s in cells})
    P = pairs_A(cells)
    one = {s: 1.0 for s in ints}
    print(f"亞型 {ints}")
    print(f"同配體跨亞型配對 n = {len(P)}")
    print(f"宣告內標參考值 {decl}  跨度 {max(decl.values())/min(decl.values()):.1f} 倍")
    print(f"內標化合物實測值 {meas}\n")

    SC = {"S-raw": one, "S-decl": decl, "S-meas": meas}
    assert all(v for v in meas.values()), f"內標實測值有缺：{meas}"

    # ---------- 1. 量綱翻轉率 ----------
    d_raw = [direction(cells, one, *p) for p in P]
    out = {}
    EXK = {_key(e) for e in EXCLUDE_SMEAS}
    denom = {}
    for name in ("S-decl", "S-meas"):
        # S-meas 依 §6 排除 4 對建構產物；S-decl 不適用（除數是宣告參考值，非自身量測）
        PP = [p for p in P if not (name == "S-meas" and _key(p) in EXK)]
        dr = [direction(cells, one, *p) for p in PP]
        dn = [direction(cells, SC[name], *p) for p in PP]
        flip = sum(1 for x, y in zip(dr, dn) if x != y)
        out[name] = flip; denom[name] = len(PP)
        print(f"翻轉率 raw → {name}: {flip}/{len(PP)} = {flip/len(PP)*100:.4f}%"
              + ("　（§6 已排除 4 對）" if name == "S-meas" else ""))

    # ---------- 2. 翻轉率的虛無分布 ----------
    rng = random.Random(SEED)
    bycol = {s: [(l, v) for (l, ss), v in cells.items() if ss == s] for s in ints}
    obs = out["S-decl"] / denom["S-decl"]
    null = []
    for _ in range(N_REV):
        sh = {}
        for s in ints:
            ls = [l for l, _ in bycol[s]]
            vs = [v for _, v in bycol[s]]
            rng.shuffle(vs)
            for l, v in zip(ls, vs):
                sh[(l, s)] = v
        dr = [direction(sh, one, *p) for p in P]
        dd = [direction(sh, decl, *p) for p in P]
        null.append(sum(1 for x, y in zip(dr, dd) if x != y) / len(P))
    null.sort()
    mean = sum(null) / len(null)
    sd = (sum((x - mean) ** 2 for x in null) / (len(null) - 1)) ** .5
    p_rev = (sum(1 for x in null if x >= obs) + 1) / (len(null) + 1)
    print(f"\n翻轉率虛無（{N_REV} 次）：平均 {mean*100:.1f}%、sd {sd*100:.1f} pp、"
          f"2.5–97.5% {null[int(.025*len(null))]*100:.1f}–{null[int(.975*len(null))]*100:.1f}%、"
          f"99th {null[int(.99*len(null))]*100:.1f}%")
    print(f"單尾 p = {p_rev:.4f}")

    # ---------- 3. 三量綱天花板 ----------
    print()
    core = [p for p in P if {p[1], p[2]} == {"avb3", "avb5"}]
    ceil_rows = []
    for name in ("S-raw", "S-decl", "S-meas"):
        full = {(a, b): direction(cells, SC[name], lg, a, b) for lg, a, b in P}
        # 全矩陣：以 (ligand,a,b) 為鍵，避免同亞型對不同配體互相覆蓋
        fd = {(lg, a, b): direction(cells, SC[name], lg, a, b) for lg, a, b in P}
        cf = max(sum(1 for (lg, a, b), d in fd.items()
                     if d != 0 and ((({s: i for i, s in enumerate(pm)}[a]) <
                                     ({s: i for i, s in enumerate(pm)}[b])) == (d == 1)))
                 for pm in itertools.permutations(ints)) / len(fd)
        cd = {(lg, a, b): direction(cells, SC[name], lg, a, b) for lg, a, b in core}
        agree = sum(1 for d in cd.values() if d == 1)
        cc = max(agree, len(cd) - agree) / len(cd)
        # PROTOCOL §6 排除規則：僅 S-meas 適用
        ex_f = {k for k in fd if _key(k) in {_key(e) for e in EXCLUDE_SMEAS}} if name == "S-meas" else set()
        ex_c = {k for k in cd if _key(k) in {_key(e) for e in EXCLUDE_SMEAS}} if name == "S-meas" else set()
        # 查核：被 §6 排除的，必定恰好是 S-meas 下的平手（兩者皆為 1.0/1.0 的後果）
        assert ex_f == {k for k, d in fd.items() if d == 0}, f"{name}: §6 排除集 ≠ 平手集"
        cf_ex = (cf * len(fd)) / (len(fd) - len(ex_f)) if ex_f else cf
        n_ok = max(agree, len(cd) - agree - len(ex_c))
        cc_ex = n_ok / (len(cd) - len(ex_c)) if ex_c else cc
        ceil_rows.append((name, cf, cc, cf_ex, cc_ex, len(ex_f), len(ex_c)))
        print(f"天花板 {name:7s}  全矩陣 §6後 {cf_ex:.4f} ({round(cf*len(fd))}/{len(fd)-len(ex_f)})"
              f"  §6前 {cf:.4f} ({round(cf*len(fd))}/{len(fd)})   "
              f"核心 §6後 {cc_ex:.4f} ({n_ok}/{len(cd)-len(ex_c)})  §6前 {cc:.4f} ({n_ok}/{len(cd)})"
              f"   [§6 排除 全{len(ex_f)}／核{len(ex_c)}]")

    # ---------- 4. 天花板的虛無基線 ----------
    rng2 = random.Random(SEED)
    keys = [(lg, a, b) for lg, a, b in P]
    perms = [{s: i for i, s in enumerate(pm)} for pm in itertools.permutations(ints)]
    nulls = []
    for _ in range(N_CEIL):
        d = {k: rng2.choice((1, -1)) for k in keys}
        nulls.append(max(sum(1 for (lg, a, b), v in d.items()
                             if (rk[a] < rk[b]) == (v == 1)) for rk in perms) / len(keys))
    nulls.sort()
    m2 = sum(nulls) / len(nulls)
    obs_ceil = next(c for nm, c, *_ in ceil_rows if nm == "S-decl")
    p_ceil = (sum(1 for x in nulls if x >= obs_ceil) + 1) / (len(nulls) + 1)
    print(f"\n天花板虛無（{N_CEIL} 次，方向獨立隨機 ±1）：平均 {m2:.4f}、"
          f"95th {nulls[int(.95*len(nulls))]:.4f}、99th {nulls[int(.99*len(nulls))]:.4f}、"
          f"max {nulls[-1]:.4f}")
    print(f"S-decl 天花板 {obs_ceil:.4f} 的單尾 p = {p_ceil:.4f}")

    # ---------- 5. 與 10× 過嚴數直接對質 ----------
    cur = {r["threshold"]: r for r in csv.DictReader(
        open(os.path.join(HERE, "mdr_curve_P-sig.csv"), encoding="utf-8"))}
    s10 = int(cur["10.0"]["A_strict"]) + int(cur["10.0"]["A_loose"])
    print(f"\n【對質】10× 框架 A 誤判數 = {s10}/161；翻轉數 = {out['S-decl']}/161 → "
          f"{'數字相同' if s10 == out['S-decl'] else '數字不同'}")

    with open(os.path.join(HERE, "secondary_endpoint_summary.csv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "value", "n", "detail"])
        w.writerow(["reversal_raw_to_decl", f"{out['S-decl']/denom['S-decl']:.6f}", denom["S-decl"], out["S-decl"]])
        w.writerow(["reversal_raw_to_meas", f"{out['S-meas']/denom['S-meas']:.6f}", denom["S-meas"], out["S-meas"]])
        w.writerow(["reversal_null_mean", f"{mean:.6f}", N_REV, f"sd={sd:.6f}"])
        w.writerow(["reversal_null_p", f"{p_rev:.6f}", N_REV, "one-sided"])
        for nm, cf, cc, cfe, cce, tf, tc in ceil_rows:
            w.writerow([f"ceiling_full_{nm}_s6_applied", f"{cfe:.6f}", len(P)-tf, f"excluded={tf}"])
            w.writerow([f"ceiling_full_{nm}_s6_absent", f"{cf:.6f}", len(P), f"excluded={tf}"])
            w.writerow([f"ceiling_core_{nm}_s6_applied", f"{cce:.6f}", len(core)-tc, f"avb3/avb5 excluded={tc}"])
            w.writerow([f"ceiling_core_{nm}_s6_absent", f"{cc:.6f}", len(core), f"avb3/avb5 excluded={tc}"])
        w.writerow(["ceiling_null_mean", f"{m2:.6f}", N_CEIL, f"95th={nulls[int(.95*len(nulls))]:.6f}"])
        w.writerow(["ceiling_null_p_Sdecl", f"{p_ceil:.6f}", N_CEIL, "one-sided"])
    print("\n✅ secondary_endpoint_summary.csv 已寫出")


if __name__ == "__main__":
    main()

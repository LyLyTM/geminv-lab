"""8 bang so lieu cho geminv-lab. Chay: python3 -m benchmarks.bench"""
import time
from collections import Counter

from geminv.core import (
    analyze, census, dihedral_gems, group_cayley_crystallizations,
    is_crystallization, random_sample,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Census chieu 2 (k=3): lien thong / crystallization / Cayley")
    for nv, norm, cap in [(2, False, None), (4, False, None),
                          (6, False, None), (8, True, None),
                          (10, True, 10), (12, True, 12)]:
        r = census(3, nv, normalized=norm, order_cap=cap)
        s = r["stats"]
        print(f"|V|={nv} norm={norm} tong={s['total']} "
              f"lien_thong={s.get('connected', 0)} "
              f"crys={s.get('crystallization', 0)} "
              f"cayley={s.get('cayley', 0)} "
              f"cayley_crys={s.get('cayley_crystallization', 0)} "
              f"khong_chia_het={r['nondivisible']}")
        print(f"   chi crys (chi,hai_phia)={r['chi_crys']}")
        print(f"   chi Cayley-crys={r['chi_cayley_crys']}")

    table("2. Ti le |G|/|V| khi lien thong (chuan hoa g0 o |V|=8)")
    for k, nv, norm in [(3, 6, False), (3, 8, True), (4, 6, True)]:
        r = census(k, nv, normalized=norm)
        print(f"k={k} |V|={nv} ti_le:so_luong={r['ratios']}")

    table("3. Cayley crystallization chieu 2 tu phan xa dihedral D_m")
    for m in range(2, 22):
        found = Counter()
        total = 0
        for combo, tup in dihedral_gems(m, 3):
            total += 1
            if is_crystallization(tup):
                a = analyze(tup)
                found[(a["chi"], a["bipartite"], a["pair_orders"])] += 1
        print(f"m={m} |V|={2*m} bo_ba={total} "
              f"crystallization={dict(sorted(found.items()))}")

    table("4. Census chieu 3 (k=4)")
    for nv, norm, cap in [(2, False, None), (4, False, None),
                          (6, True, None), (8, True, 8)]:
        r = census(4, nv, normalized=norm, order_cap=cap)
        s = r["stats"]
        print(f"|V|={nv} norm={norm} tong={s['total']} "
              f"lien_thong={s.get('connected', 0)} "
              f"crys={s.get('crystallization', 0)} "
              f"crys_trung_doi_hop={s.get('crys_equal_involutions', 0)} "
              f"cayley_crys={s.get('cayley_crystallization', 0)} "
              f"cayley_crys_phan_biet={s.get('cayley_crys_distinct', 0)}")
        if r["residue_patterns"]:
            print(f"   mau chi residue (chis,hai_phia,so_phan_biet)="
                  f"{r['residue_patterns']}")

    table("5. Cayley crystallization tu nhom co ten (k=3 va k=4)")
    for name in ("D8", "S4", "A5", "S5", "S4xZ2"):
        for k in (3, 4):
            r = group_cayley_crystallizations(name, k)
            print(f"{name} |G|={r['order']} doi_hop={r['involutions']} "
                  f"k={k} tong={r['total']} {r['found']}")

    table("6. Doi hop trung nhau")
    print("k=3: crystallization co doi hop trung chi o |V|=2 "
          "(xoa mau thu ba con hai doi hop bang nhau: chi cac cap).")
    for nv, norm in [(4, False), (6, True)]:
        r = census(4, nv, normalized=norm)
        s = r["stats"]
        print(f"k=4 |V|={nv} crys={s.get('crystallization', 0)} "
              f"trong_do_trung={s.get('crys_equal_involutions', 0)} "
              f"cayley_crys_phan_biet="
              f"{s.get('cayley_crys_distinct', 0)}")

    table("7. Lay mau ngau nhien (seed 7, 400 mau, cap nhom 5000)")
    for k, nv in [(3, 10), (3, 20), (3, 40), (4, 12), (4, 24)]:
        r = random_sample(k, nv, 400, seed=7)
        print(f"k={k} |V|={nv} lien_thong={r['connected']}/400 "
              f"crys={r['crystallization']} cayley={r['cayley']} "
              f"vuot_cap={r['capped']} ti_le_trung_vi_chua_cap={r['ratio_median']} "
              f"ti_le_max={r['ratio_max']}")

    table("8. Coxeter labels cua Cayley crystallization chieu 2 da biet")
    print("RP^2 |V|=4: (2,2,2); torus |V|=6: (3,3,3); "
          "genus g: D_{2g+1} labels (2g+1,2g+1,2g+1), |V|=4g+2.")
    for m in (3, 5, 7, 9, 11):
        labels = Counter()
        for combo, tup in dihedral_gems(m, 3):
            if is_crystallization(tup):
                labels[analyze(tup)["pair_orders"]] += 1
        print(f"m={m} labels={dict(labels)}")

    print(f"\nTong thoi gian: {time.time() - t0:.1f} giay")


if __name__ == "__main__":
    main()

"""Benchmark tables for walshresil-lab (exact, standard library only)."""

import time

from walshresil.core import (
    affine_flip_census,
    census4,
    ea_census4,
    flip_census,
    hillclimb_resilient,
    linear_tt,
    majority_tt,
    random_balanced,
    stats,
    structured_families,
)


def main():
    t0 = time.time()

    print("== 1. Census of all 65536 functions, n=4 ==")
    c = census4()
    for key in ("res", "supp", "nl", "deg", "ai"):
        print(f"  {key}: {c[key]}")
    print(f"  bent: {c['bent']}  plateaued levels: {c['plateaued']}")

    print("== 2. Joint support/nonlinearity, n=4 ==")
    print(f"  (supp, nl): {c['joint_supp_nl']}")

    print("== 3. Resilience trade-offs, n=4 ==")
    print(f"  max nl by res: {c['maxnl_by_res']}")
    print(f"  supp range by res: {c['supp_range_by_res']}")
    print(f"  (ai, res): {c['ai_res']}")

    print("== 4. Classical constraints checked on the full census ==")
    print(f"  Parseval violations: {c['parseval_viol']}")
    print(f"  Siegenthaler (res + deg <= 3) violations: {c['siegenthaler_viol']}")
    print(f"  divisibility violations: {c['divisibility_viol']}")

    print("== 5. Extended-affine moves, n=4 (3 moves x 65536) ==")
    ea = ea_census4()
    print(f"  invariance violations (supp, nl): {ea['inv_viol']}")
    print(f"  resilience changes: {ea['res_changes']}")
    print(f"  degree changes: {ea['deg_changes']}")

    print("== 6. Flipping k bits of linear x0 ==")
    for n, ks in ((5, (1, 2, 3, 4)), (6, (1, 2, 3))):
        for k in ks:
            r = flip_census(linear_tt(n), n, k)
            print(
                f"  n={n} k={k}: supp {r['supp']} res {r['res']} "
                f"balanced {r['balanced']} best {r['best_key']} at {r['best_set']}"
            )

    print("== 7. Flipping an affine coset of x0, n=6 ==")
    for d, row in affine_flip_census(6).items():
        print(f"  dim {d} (size {1 << d}): {row['sets']} sets, (supp,res,nl) {row['supp_res_nl']}")

    print("== 8. Flipping k bits of majority ==")
    for n, ks in ((5, (1, 2, 3, 4)), (7, (1, 2))):
        print(f"  maj{n} base: {stats(majority_tt(n), n, with_ai=True)}")
        for k in ks:
            r = flip_census(majority_tt(n), n, k)
            print(
                f"  n={n} k={k}: supp {r['supp']} res {r['res']} "
                f"balanced {r['balanced']} best {r['best_key']} at {r['best_set']}"
            )

    print("== 9. Structured families and hill-climbed resilient examples ==")
    for name, st in structured_families().items():
        print(f"  {name}: {st}")
    for n, seed in ((6, 11), (7, 11)):
        h = hillclimb_resilient(n, seed)
        print(f"  hillclimb n={n}: penalty {h['penalty']} steps {h['steps']} {h['stats']}")

    print("== 10. Random balanced functions (seeded) ==")
    for n, trials in ((5, 1000), (6, 1000), (7, 300), (8, 300)):
        r = random_balanced(n, trials, seed=20261226)
        print(f"  n={n} trials={trials}: res {r['res']} supp {r['supp']}")

    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()

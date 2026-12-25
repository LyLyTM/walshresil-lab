"""Exact small-scale census of Walsh support and resilience of Boolean functions.

A Boolean function f: {0,1}^n -> {0,1} is stored as a truth-table integer
``tt`` whose bit ``x`` is ``f(x)``.  The Walsh transform is
``W_f(a) = sum_x (-1)^(f(x) + a.x)`` computed by FWHT over the integers.
Classical t-resilience means ``W_f(a) = 0`` for all ``wt(a) <= t``
(in particular t >= 0 implies f is balanced); unbalanced functions get
resilience -1 here.  Everything is exact integer arithmetic, standard
library only.
"""

from collections import Counter
from itertools import combinations
import math
import random


def walsh(tt, n):
    """Walsh spectrum [W_f(a) for a in range(2^n)] by FWHT."""
    size = 1 << n
    a = [1 if ((tt >> x) & 1) == 0 else -1 for x in range(size)]
    h = 1
    while h < size:
        for i in range(0, size, 2 * h):
            for j in range(i, i + h):
                u, v = a[j], a[j + h]
                a[j] = u + v
                a[j + h] = u - v
        h *= 2
    return a


def resilience(W, n):
    """Largest t with W(a) = 0 for all wt(a) <= t; -1 if unbalanced."""
    t = -1
    for k in range(n + 1):
        if all(W[a] == 0 for a in range(1 << n) if bin(a).count("1") <= k):
            t = k
        else:
            break
    return t


def anf_degree(tt, n):
    """Algebraic degree via the Möbius (ANF) transform; -1 for f = 0."""
    a = [(tt >> x) & 1 for x in range(1 << n)]
    h = 1
    while h < (1 << n):
        for i in range(0, 1 << n, 2 * h):
            for j in range(i, i + h):
                a[j + h] ^= a[j]
        h *= 2
    return max((bin(i).count("1") for i, v in enumerate(a) if v), default=-1)


def _rank_gf2(rows):
    basis = {}
    rank = 0
    for row in rows:
        x = row
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                basis[b] = x
                rank += 1
                break
    return rank


def algebraic_immunity(tt, n):
    """Min degree of a nonzero annihilator of f or of f+1 (exact GF(2) rank)."""
    full = (1 << (1 << n)) - 1
    for d in range(n + 1):
        mons = [m for m in range(1 << n) if bin(m).count("1") <= d]
        for target in (tt, tt ^ full):
            rows = []
            for x in range(1 << n):
                if (target >> x) & 1:
                    row = 0
                    for i, m in enumerate(mons):
                        if m & ~x == 0:
                            row |= 1 << i
                    rows.append(row)
            if _rank_gf2(rows) < len(mons):
                return d
    return n


def stats(tt, n, with_ai=False):
    W = walsh(tt, n)
    out = {
        "res": resilience(W, n),
        "supp": sum(1 for w in W if w),
        "nl": (1 << (n - 1)) - max(abs(w) for w in W) // 2,
        "deg": anf_degree(tt, n),
        "wt": bin(tt).count("1"),
        "maxW": max(abs(w) for w in W),
    }
    if with_ai:
        out["ai"] = algebraic_immunity(tt, n)
    return out


def census4():
    """Full census of all 65536 Boolean functions in 4 variables."""
    res, supp, nl, deg, ai_c = Counter(), Counter(), Counter(), Counter(), Counter()
    joint_supp_nl, ai_res, plateaued = Counter(), Counter(), Counter()
    maxnl_by_res, supp_range = {}, {}
    bent = 0
    parseval_viol = 0
    siegenthaler_viol = 0
    divisibility_viol = 0
    for tt in range(1 << 16):
        W = walsh(tt, 4)
        if sum(w * w for w in W) != 256:
            parseval_viol += 1
        r = resilience(W, 4)
        s = sum(1 for w in W if w)
        nl_v = 8 - max(abs(w) for w in W) // 2
        d = anf_degree(tt, 4)
        a = algebraic_immunity(tt, 4)
        res[r] += 1
        supp[s] += 1
        nl[nl_v] += 1
        deg[d] += 1
        ai_c[a] += 1
        joint_supp_nl[(s, nl_v)] += 1
        ai_res[(a, r)] += 1
        maxnl_by_res[r] = max(maxnl_by_res.get(r, -1), nl_v)
        lo, hi = supp_range.get(r, (s, s))
        supp_range[r] = (min(lo, s), max(hi, s))
        vals = {abs(w) for w in W if w}
        if len(vals) == 1:
            plateaued[next(iter(vals))] += 1
        if all(abs(w) == 4 for w in W):
            bent += 1
        if 0 <= r < 3 and r + d > 3:
            siegenthaler_viol += 1
        if any(w % 2 for w in W):
            divisibility_viol += 1
        if W[0] == 0 and any(w % 4 for w in W):
            divisibility_viol += 1
        if d > 0 and any(w % (1 << math.ceil(4 / d)) for w in W):
            divisibility_viol += 1
    return {
        "res": dict(sorted(res.items())),
        "supp": dict(sorted(supp.items())),
        "nl": dict(sorted(nl.items())),
        "deg": dict(sorted(deg.items())),
        "ai": dict(sorted(ai_c.items())),
        "joint_supp_nl": dict(sorted(joint_supp_nl.items())),
        "ai_res": dict(sorted(ai_res.items())),
        "plateaued": dict(sorted(plateaued.items())),
        "maxnl_by_res": dict(sorted(maxnl_by_res.items())),
        "supp_range_by_res": dict(sorted(supp_range.items())),
        "bent": bent,
        "parseval_viol": parseval_viol,
        "siegenthaler_viol": siegenthaler_viol,
        "divisibility_viol": divisibility_viol,
    }


def permute_vars(tt, n, perm):
    out = 0
    for x in range(1 << n):
        y = 0
        for i, p in enumerate(perm):
            if (x >> i) & 1:
                y |= 1 << p
        if (tt >> y) & 1:
            out |= 1 << x
    return out


def add_affine(tt, n, a, c):
    out = 0
    for x in range(1 << n):
        v = ((tt >> x) & 1) ^ (bin(a & x).count("1") & 1) ^ c
        if v:
            out |= 1 << x
    return out


def ea_census4():
    """Extended-affine moves on all 4-variable functions.

    Support size and nonlinearity must be invariant; classical resilience
    is not.  Degree can only move for affine/constant inputs.
    """
    inv_viol = Counter()
    res_changes = Counter()
    deg_changes = Counter()
    for tt in range(1 << 16):
        s0 = stats(tt, 4)
        moves = (
            permute_vars(tt, 4, [1, 0, 3, 2]),
            add_affine(tt, 4, 0b0101, 1),
            add_affine(permute_vars(tt, 4, [3, 2, 1, 0]), 4, 0b0011, 0),
        )
        for tt2 in moves:
            s1 = stats(tt2, 4)
            for key in ("supp", "nl"):
                if s0[key] != s1[key]:
                    inv_viol[key] += 1
            if s0["res"] != s1["res"]:
                res_changes[(s0["res"], s1["res"])] += 1
            if s0["deg"] != s1["deg"]:
                deg_changes[(s0["deg"], s1["deg"])] += 1
    return {
        "inv_viol": dict(inv_viol),
        "res_changes": dict(sorted(res_changes.items())),
        "deg_changes": dict(sorted(deg_changes.items())),
    }


def linear_tt(n):
    return sum(1 << x for x in range(1 << n) if x & 1)


def majority_tt(n):
    return sum(1 << x for x in range(1 << n) if bin(x).count("1") * 2 > n)


def flip_census(base, n, k):
    """All ways to flip exactly k truth-table bits of ``base``."""
    supp, res = Counter(), Counter()
    balanced = 0
    best = None
    for S in combinations(range(1 << n), k):
        tt = base
        for s in S:
            tt ^= 1 << s
        st = stats(tt, n)
        supp[st["supp"]] += 1
        res[st["res"]] += 1
        if st["wt"] == 1 << (n - 1):
            balanced += 1
        key = (st["res"], st["nl"], -st["supp"])
        if best is None or key > best[0]:
            best = (key, S, st)
    return {
        "supp": dict(sorted(supp.items())),
        "res": dict(sorted(res.items())),
        "balanced": balanced,
        "best_key": best[0],
        "best_set": best[1],
        "best_stats": best[2],
    }


def affine_flip_census(n=6):
    """Flip a whole affine coset of the linear function x0, by dimension."""
    base = linear_tt(n)
    seen = {}
    out = {}
    for d in range(0, n - 1):
        for basis in combinations(range(1, 1 << n), d):
            span = {0}
            for b in basis:
                span |= {s ^ b for s in list(span)}
            if len(span) != 1 << d:
                continue
            for c in range(1 << n):
                S = frozenset(s ^ c for s in span)
                if S in seen:
                    continue
                tt = base
                for s in S:
                    tt ^= 1 << s
                seen[S] = stats(tt, n)
        vals = Counter(
            (v["supp"], v["res"], v["nl"]) for k, v in seen.items() if len(k) == 1 << d
        )
        out[d] = {
            "sets": sum(1 for k in seen if len(k) == 1 << d),
            "supp_res_nl": dict(sorted(vals.items())),
        }
    return out


def from_anf(n, terms):
    tt = 0
    for x in range(1 << n):
        v = 0
        for m in terms:
            if m & ~x == 0:
                v ^= 1
        if v:
            tt |= 1 << x
    return tt


def structured_families():
    fams = {
        "x0x1+x2x3+x4 (n=5)": (5, from_anf(5, [0b00011, 0b01100, 0b10000])),
        "bent6 x0x3+x1x4+x2x5": (6, from_anf(6, [0b001001, 0b010010, 0b100100])),
        "bent6+x0": (6, from_anf(6, [0b001001, 0b010010, 0b100100, 0b000001])),
        "quad5 x0x1+x2x3": (5, from_anf(5, [0b00011, 0b01100])),
        "maj5": (5, majority_tt(5)),
        "maj7": (7, majority_tt(7)),
        "maj7 flip wt<=1 or wt>=6": (
            7,
            majority_tt(7)
            ^ sum(
                1 << x
                for x in range(128)
                if bin(x).count("1") <= 1 or bin(x).count("1") >= 6
            ),
        ),
    }
    return {name: stats(tt, n, with_ai=True) for name, (n, tt) in fams.items()}


def hillclimb_resilient(n, seed):
    """Balanced swap hill-climbing on sum of W(a)^2 over wt(a) <= 1."""
    rng = random.Random(seed)
    pts = list(range(1 << n))
    rng.shuffle(pts)
    tt = sum(1 << x for x in pts[: (1 << (n - 1))])

    def penalty(t):
        W = walsh(t, n)
        return sum(W[a] ** 2 for a in range(1 << n) if bin(a).count("1") <= 1)

    cur = penalty(tt)
    steps = 0
    improved = True
    while improved and cur > 0:
        improved = False
        ones = [x for x in range(1 << n) if (tt >> x) & 1]
        zeros = [x for x in range(1 << n) if not (tt >> x) & 1]
        rng.shuffle(ones)
        rng.shuffle(zeros)
        for a in ones:
            for b in zeros:
                tt2 = tt ^ (1 << a) ^ (1 << b)
                p = penalty(tt2)
                if p < cur:
                    tt, cur = tt2, p
                    steps += 1
                    improved = True
                    break
            if improved:
                break
    return {"tt": tt, "penalty": cur, "steps": steps, "stats": stats(tt, n, with_ai=True)}


def random_balanced(n, trials, seed):
    rng = random.Random(seed)
    res, supp = Counter(), Counter()
    for _ in range(trials):
        pts = list(range(1 << n))
        rng.shuffle(pts)
        tt = sum(1 << x for x in pts[: (1 << (n - 1))])
        st = stats(tt, n)
        res[st["res"]] += 1
        supp[st["supp"]] += 1
    return {"res": dict(sorted(res.items())), "supp": dict(sorted(supp.items()))}

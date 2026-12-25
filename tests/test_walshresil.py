import unittest

from walshresil.core import (
    add_affine,
    affine_flip_census,
    algebraic_immunity,
    anf_degree,
    census4,
    ea_census4,
    flip_census,
    from_anf,
    hillclimb_resilient,
    linear_tt,
    majority_tt,
    permute_vars,
    random_balanced,
    resilience,
    stats,
    structured_families,
    walsh,
)


class TestBasics(unittest.TestCase):
    def test_walsh_linear(self):
        W = walsh(linear_tt(4), 4)
        self.assertEqual(W[1], 16)
        self.assertEqual(sum(1 for w in W if w), 1)

    def test_walsh_constant(self):
        self.assertEqual(walsh(0, 3)[0], 8)
        self.assertEqual(resilience(walsh(0, 3), 3), -1)

    def test_parity_resilience(self):
        tt = from_anf(4, [0b0001, 0b0010, 0b0100, 0b1000])
        self.assertEqual(stats(tt, 4)["res"], 3)

    def test_degree(self):
        self.assertEqual(anf_degree(0, 4), -1)
        self.assertEqual(anf_degree(from_anf(4, [0b0111]), 4), 3)
        self.assertEqual(anf_degree(majority_tt(5), 5), 4)

    def test_ai_majority_optimal(self):
        self.assertEqual(algebraic_immunity(majority_tt(5), 5), 3)
        self.assertEqual(algebraic_immunity(majority_tt(7), 7), 4)

    def test_ai_affine(self):
        self.assertEqual(algebraic_immunity(linear_tt(5), 5), 1)
        self.assertEqual(algebraic_immunity(0, 5), 0)

    def test_parseval_sample(self):
        for tt in (0x1234, 0xBEEF, majority_tt(5)):
            n = 4 if tt < 1 << 16 else 5
            W = walsh(tt, n)
            self.assertEqual(sum(w * w for w in W), 1 << (2 * n))


class TestCensus4(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = census4()

    def test_resilience_distribution(self):
        self.assertEqual(
            self.c["res"], {-1: 52666, 0: 12648, 1: 212, 2: 8, 3: 2}
        )

    def test_support_sizes_only_five_values(self):
        self.assertEqual(
            self.c["supp"], {1: 32, 4: 1120, 8: 3840, 10: 26880, 16: 33664}
        )

    def test_nonlinearity_distribution(self):
        self.assertEqual(
            self.c["nl"], {0: 32, 1: 512, 2: 3840, 3: 17920, 4: 28000, 5: 14336, 6: 896}
        )

    def test_bent_count(self):
        self.assertEqual(self.c["bent"], 896)

    def test_plateaued(self):
        self.assertEqual(self.c["plateaued"], {4: 896, 8: 1120, 16: 32})

    def test_joint_supp_nl(self):
        self.assertEqual(self.c["joint_supp_nl"][(4, 4)], 1120)
        self.assertEqual(self.c["joint_supp_nl"][(10, 4)], 26880)
        self.assertEqual(self.c["joint_supp_nl"][(16, 6)], 896)

    def test_resilience_tradeoffs(self):
        self.assertEqual(self.c["maxnl_by_res"], {-1: 6, 0: 4, 1: 4, 2: 0, 3: 0})
        self.assertEqual(self.c["supp_range_by_res"][1], (1, 4))
        self.assertEqual(self.c["supp_range_by_res"][0], (1, 10))

    def test_ai_res_joint(self):
        # 200 nonlinear 1-resilient functions, all with optimal AI = 2;
        # the other 12 are affine (AI = 1).
        self.assertEqual(self.c["ai_res"][(2, 1)], 200)
        self.assertEqual(self.c["ai_res"][(1, 1)], 12)
        self.assertEqual(self.c["ai"], {0: 2, 1: 10582, 2: 54952})

    def test_classical_constraints(self):
        self.assertEqual(self.c["parseval_viol"], 0)
        self.assertEqual(self.c["siegenthaler_viol"], 0)
        self.assertEqual(self.c["divisibility_viol"], 0)


class TestEA(unittest.TestCase):
    def test_ea_census(self):
        ea = ea_census4()
        self.assertEqual(ea["inv_viol"], {})
        # resilience moves both ways under EA moves
        self.assertEqual(ea["res_changes"][(1, 3)], 4)
        self.assertEqual(ea["res_changes"][(3, 1)], 4)
        self.assertEqual(ea["res_changes"][(0, 2)], 8)
        # degree only moves among affine/constant functions
        self.assertEqual(
            ea["deg_changes"], {(-1, 1): 2, (0, 1): 2, (1, -1): 2, (1, 0): 2}
        )

    def test_add_affine_shifts_support(self):
        tt = from_anf(4, [0b0001, 0b0010, 0b0100, 0b1000])  # parity, res 3
        tt2 = add_affine(tt, 4, 0b0001, 0)
        self.assertEqual(stats(tt, 4)["res"], 3)
        self.assertEqual(stats(tt2, 4)["res"], 2)
        self.assertEqual(stats(tt, 4)["supp"], stats(tt2, 4)["supp"])

    def test_permute_keeps_resilience(self):
        tt = majority_tt(5)
        tt2 = permute_vars(tt, 5, [4, 3, 2, 1, 0])
        self.assertEqual(stats(tt, 5), stats(tt2, 5))


class TestPerturbations(unittest.TestCase):
    def test_linear_flips_never_resilient1(self):
        for k in (1, 2, 3, 4):
            r = flip_census(linear_tt(5), 5, k)
            self.assertNotIn(1, r["res"])
        r = flip_census(linear_tt(5), 5, 2)
        self.assertEqual(r["supp"], {16: 496})
        self.assertEqual(r["balanced"], 256)

    def test_odd_flips_unbalance(self):
        for base, n in ((linear_tt(5), 5), (majority_tt(5), 5), (majority_tt(7), 7)):
            r = flip_census(base, n, 1)
            self.assertEqual(r["balanced"], 0)
            self.assertEqual(r["supp"], {1 << n: 1 << n})

    def test_majority_flips(self):
        r = flip_census(majority_tt(5), 5, 2)
        self.assertEqual(r["supp"][10], 15)
        self.assertEqual(r["best_key"], (0, 12, -16))
        self.assertEqual(r["best_set"], (0, 31))
        r7 = flip_census(majority_tt(7), 7, 2)
        self.assertEqual(r7["supp"], {64: 64, 96: 8064})

    def test_affine_coset_flips(self):
        out = affine_flip_census(6)
        for d in range(5):
            for (supp, res, nl) in out[d]["supp_res_nl"]:
                self.assertEqual(supp, 1 << (6 - d))
                self.assertLessEqual(res, 0)
        self.assertIn((4, 0, 16), out[4]["supp_res_nl"])


class TestFamilies(unittest.TestCase):
    def test_structured(self):
        fams = structured_families()
        self.assertEqual(fams["bent6 x0x3+x1x4+x2x5"]["nl"], 28)
        self.assertEqual(fams["bent6 x0x3+x1x4+x2x5"]["supp"], 64)
        shell = fams["maj7 flip wt<=1 or wt>=6"]
        self.assertEqual((shell["res"], shell["supp"], shell["nl"], shell["deg"]), (0, 64, 56, 2))
        self.assertEqual(fams["maj7"]["ai"], 4)

    def test_hillclimb_resilient(self):
        h = hillclimb_resilient(6, seed=11)
        self.assertEqual(h["penalty"], 0)
        self.assertEqual(h["stats"]["res"], 1)
        self.assertEqual(h["stats"]["ai"], 3)  # optimal AI with resilience 1

    def test_random_balanced_rarely_resilient(self):
        r = random_balanced(6, 1000, seed=20261226)
        self.assertEqual(r["res"], {0: 1000})
        r5 = random_balanced(5, 1000, seed=20261226)
        self.assertEqual(r5["res"].get(1, 0), 1)


if __name__ == "__main__":
    unittest.main()

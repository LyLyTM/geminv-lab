import unittest
from itertools import product

from geminv.core import (
    analyze, bicolored_cycles, census, components, compose,
    dihedral_gems, dihedral_reflection, euler_characteristic,
    fpf_involutions, group_cayley_crystallizations, group_order,
    is_bipartite, is_crystallization, pair_orders, perm_order,
    random_sample, residue_chis,
)


class TestBasics(unittest.TestCase):
    def test_fpf_counts(self):
        self.assertEqual([len(fpf_involutions(nv)) for nv in (2, 4, 6, 8)],
                         [1, 3, 15, 105])

    def test_fpf_are_involutions_without_fixed_points(self):
        for nv in (2, 4, 6):
            for p in fpf_involutions(nv):
                self.assertTrue(all(p[x] != x for x in range(nv)))
                self.assertTrue(all(p[p[x]] == x for x in range(nv)))

    def test_compose_and_order(self):
        p = (1, 0, 3, 2)
        q = (1, 2, 3, 0)
        self.assertEqual(compose(p, p), (0, 1, 2, 3))
        self.assertEqual(perm_order(q), 4)
        self.assertEqual(perm_order(compose(p, q)), 2)

    def test_components(self):
        g = (1, 0, 3, 2)
        self.assertEqual(components([g]), 2)
        self.assertEqual(components([g, (2, 3, 0, 1)]), 1)


class TestExamples(unittest.TestCase):
    def test_trivial_sphere_equal_involutions(self):
        tup = ((1, 0), (1, 0), (1, 0))
        a = analyze(tup)
        self.assertTrue(a["crystallization"])
        self.assertTrue(a["cayley"])
        self.assertEqual(a["chi"], 2)
        self.assertEqual(a["distinct"], 1)

    def test_rp2_cayley_crystallization(self):
        # three distinct double transpositions on 4 vertices: group V4
        tup = ((1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0))
        a = analyze(tup)
        self.assertTrue(a["crystallization"])
        self.assertTrue(a["cayley"])
        self.assertEqual(a["group_order"], 4)
        self.assertEqual(a["chi"], 1)
        self.assertFalse(a["bipartite"])
        self.assertEqual(a["pair_orders"], (2, 2, 2))

    def test_torus_dihedral(self):
        tup = tuple(dihedral_reflection(3, a) for a in range(3))
        a = analyze(tup)
        self.assertTrue(a["crystallization"])
        self.assertTrue(a["cayley"])
        self.assertEqual(a["chi"], 0)
        self.assertTrue(a["bipartite"])
        self.assertEqual(a["pair_orders"], (3, 3, 3))

    def test_equal_involutions_not_crystallization_beyond_trivial(self):
        # deleting the third color leaves two equal involutions: pairs only
        for nv in (4, 6):
            for g in fpf_involutions(nv):
                for h in fpf_involutions(nv):
                    self.assertFalse(is_crystallization((g, g, h)))

    def test_bicolored_cycles(self):
        g = (1, 0, 3, 2)
        h = (2, 3, 0, 1)
        self.assertEqual(bicolored_cycles(g, g), 2)
        self.assertEqual(bicolored_cycles(g, h), 1)


class TestCensusSurface(unittest.TestCase):
    def test_census_nv4(self):
        r = census(3, 4)
        self.assertEqual(r["stats"]["total"], 27)
        self.assertEqual(r["stats"]["connected"], 24)
        self.assertEqual(r["stats"]["crystallization"], 6)
        self.assertEqual(r["stats"]["cayley_crystallization"], 6)
        self.assertEqual(r["chi_cayley_crys"], {(1, False): 6})
        self.assertEqual(r["nondivisible"], 0)

    def test_census_nv6(self):
        r = census(3, 6)
        self.assertEqual(r["stats"]["total"], 3375)
        self.assertEqual(r["stats"]["connected"], 3000)
        self.assertEqual(r["stats"]["crystallization"], 480)
        self.assertEqual(r["stats"]["cayley_crystallization"], 120)
        # Cayley crystallizations are exactly the tori; Klein bottles
        # (chi 0, non-bipartite) are never Cayley at this size
        self.assertEqual(r["chi_cayley_crys"], {(0, True): 120})
        self.assertEqual(r["chi_crys"], {(0, False): 360, (0, True): 120})
        self.assertEqual(r["ratios"], {1: 480, 2: 1080, 4: 1440})
        self.assertEqual(r["nondivisible"], 0)

    def test_census_nv8_normalized_no_cayley_crystallization(self):
        r = census(3, 8, normalized=True)
        self.assertEqual(r["stats"]["crystallization"], 960)
        self.assertEqual(r["stats"].get("cayley_crystallization", 0), 0)
        self.assertEqual(r["chi_crys"], {(-1, False): 960})
        self.assertEqual(r["nondivisible"], 0)

    def test_ratio_divisibility_bruteforce(self):
        for tup in product(fpf_involutions(6), repeat=3):
            if components(tup) == 1:
                self.assertEqual(group_order(tup) % 6, 0)


class TestDihedral(unittest.TestCase):
    def test_even_m_no_crystallization(self):
        for m in (2, 4, 6, 8, 10):
            for combo, tup in dihedral_gems(m, 3):
                self.assertFalse(is_crystallization(tup))

    def test_odd_m_genus(self):
        # m = 2g+1: chi = 3 - m = 2 - 2g, orientable, Cayley
        for m, chi in ((3, 0), (5, -2), (7, -4), (9, -6), (11, -8)):
            found = [analyze(tup) for combo, tup in dihedral_gems(m, 3)
                     if is_crystallization(tup)]
            self.assertTrue(found)
            for a in found:
                self.assertEqual(a["chi"], chi)
                self.assertTrue(a["bipartite"])
                self.assertTrue(a["cayley"])
                self.assertEqual(a["pair_orders"], (m, m, m))


class TestDimension3(unittest.TestCase):
    def test_census_nv4_all_equal(self):
        r = census(4, 4)
        self.assertEqual(r["stats"]["total"], 81)
        self.assertEqual(r["stats"]["crystallization"], 54)
        self.assertEqual(r["stats"]["cayley_crystallization"], 54)
        # only 3 fpf involutions exist on 4 vertices, so 4 colors repeat
        self.assertEqual(r["stats"]["crys_equal_involutions"], 54)
        self.assertEqual(r["stats"].get("cayley_crys_distinct", 0), 0)

    def test_census_nv6_normalized(self):
        r = census(4, 6, normalized=True)
        self.assertEqual(r["stats"]["connected"], 3296)
        self.assertEqual(r["stats"]["crystallization"], 2256)
        self.assertEqual(r["stats"]["cayley_crystallization"], 72)
        self.assertEqual(r["stats"].get("cayley_crys_distinct", 0), 0)
        self.assertEqual(r["nondivisible"], 0)

    def test_residue_chis_shape(self):
        tup = tuple(dihedral_reflection(4, a) for a in range(4))
        chis = residue_chis(tup)
        self.assertEqual(len(chis), 4)
        self.assertTrue(is_crystallization(tup))
        self.assertTrue(is_bipartite(tup))


class TestGroupConstructions(unittest.TestCase):
    def test_k3_no_cayley_crystallization_in_named_groups(self):
        # deleting a color leaves two involutions, which generate a
        # dihedral group; none of these groups is dihedral
        for name in ("S4", "A5", "S5", "S4xZ2"):
            r = group_cayley_crystallizations(name, 3)
            self.assertEqual(r["total"], 0, name)

    def test_d8_k4_unique(self):
        r = group_cayley_crystallizations("D8", 4)
        self.assertEqual(r["order"], 8)
        self.assertEqual(r["total"], 1)

    def test_s4_k4_has_bipartite_examples(self):
        r = group_cayley_crystallizations("S4", 4)
        self.assertEqual(r["total"], 15)
        self.assertTrue(any(key.startswith("(True") for key in r["found"]))

    def test_a5_k4_all_nonbipartite(self):
        # A5 has no index-2 subgroup, so no parity homomorphism exists
        r = group_cayley_crystallizations("A5", 4)
        self.assertGreater(r["total"], 0)
        self.assertTrue(all(key.startswith("(False") for key in r["found"]))


class TestSampling(unittest.TestCase):
    def test_random_sample_deterministic(self):
        a = random_sample(3, 12, 200, seed=7)
        b = random_sample(3, 12, 200, seed=7)
        self.assertEqual(a, b)
        self.assertGreater(a["connected"], 150)


if __name__ == "__main__":
    unittest.main()


class TestWeightedCensus(unittest.TestCase):
    def test_orbit_reps_weights_sum(self):
        from geminv.core import _centralizer_orbit_reps
        for nv in (4, 6, 8, 10):
            invs = fpf_involutions(nv)
            reps = _centralizer_orbit_reps(nv, invs)
            self.assertEqual(sum(w for _r, w in reps), len(invs))

    def test_normalized_slice_is_labeled_over_involution_count(self):
        labeled = census(3, 6)
        sliced = census(3, 6, normalized=True)
        for key, value in sliced["stats"].items():
            self.assertEqual(labeled["stats"][key], 15 * value, key)

    def test_census_nv10_genus2(self):
        r = census(3, 10, normalized=True, order_cap=10)
        self.assertEqual(r["stats"]["crystallization"], 56832)
        self.assertEqual(r["stats"]["cayley_crystallization"], 1152)
        self.assertEqual(r["chi_cayley_crys"], {(-2, True): 1152})
        self.assertEqual(r["chi_crys"],
                         {(-2, False): 53760, (-2, True): 3072})

    def test_census_nv12_no_cayley_crystallization(self):
        r = census(3, 12, normalized=True, order_cap=12)
        self.assertEqual(r["stats"].get("cayley_crystallization", 0), 0)
        self.assertEqual(r["chi_crys"], {(-3, False): 5176320})

    def test_chi_forced_by_vertex_count(self):
        # crystallization => each color pair is connected => each
        # bicolored cycle count is 1 => chi = 3 - |V|/2 exactly
        for nv, chi in ((4, 1), (6, 0), (8, -1), (10, -2)):
            r = census(3, nv, normalized=True, order_cap=nv)
            self.assertTrue(all(c == chi for c, _b in r["chi_crys"]))

    def test_dimension3_nv8_distinct_cayley(self):
        r = census(4, 8, normalized=True, order_cap=8)
        self.assertEqual(r["stats"]["cayley_crystallization"], 624)
        self.assertEqual(r["stats"]["cayley_crys_distinct"], 192)

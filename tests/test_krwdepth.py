import unittest
from collections import Counter

from krwdepth.core import (
    compose, compose_mixed, counting_bound_depth, depth_levels, depth_of,
    distribution, family, has_literal_restriction, is_affine, is_monotone,
    leaf_sizes, literals, mux_table, positive_literals, restrict,
    sensitivity, weight,
)

L2 = depth_levels(2, 2)
L3 = depth_levels(3, 4)
L4_3 = depth_levels(4, 3)  # depth<=3 only: fast


class TestCensus(unittest.TestCase):
    def test_level_sizes_n3(self):
        self.assertEqual([len(s) for s in L3], [8, 32, 126, 238, 256])

    def test_distribution_n2(self):
        self.assertEqual(sorted(distribution(2, L2).items()),
                         [(0, 6), (1, 8), (2, 2)])

    def test_distribution_n3(self):
        self.assertEqual(sorted(distribution(3, L3).items()),
                         [(0, 8), (1, 24), (2, 94), (3, 112), (4, 18)])

    def test_xor_depth2(self):
        self.assertEqual(depth_of(0b0110, L2), 2)
        self.assertEqual(depth_of(0b1001, L2), 2)

    def test_parity3_extremal(self):
        self.assertEqual(depth_of(family(3, "parity"), L3), 4)

    def test_extremal_n3_structure(self):
        ext = [f for f in range(256) if depth_of(f, L3) == 4]
        self.assertEqual(len(ext), 18)
        self.assertEqual(Counter(weight(f) for f in ext), {3: 8, 5: 8, 4: 2})
        self.assertEqual(sum(is_affine(f, 3) for f in ext), 2)

    def test_complement_same_depth(self):
        for f in range(256):
            self.assertEqual(depth_of(f, L3), depth_of(255 ^ f, L3))

    def test_restriction_never_increases_depth(self):
        for f in range(256):
            for v in range(3):
                for val in (0, 1):
                    self.assertLessEqual(
                        depth_of(restrict(f, 3, v, val), L2), depth_of(f, L3))


class TestComposition(unittest.TestCase):
    def test_self_composition_additive_2var(self):
        # D(f o f) = 2 D(f): upper by substitution, lower by census level
        # (depth<=3 level for 4 vars) plus the f=depth1 cases in level 2.
        for f in range(16):
            comp = compose(f, f)
            d = depth_of(comp, L4_3)
            if depth_of(f, L2) == 2:
                self.assertIsNone(d)  # so D >= 4 = 2*2
            elif depth_of(f, L2) == 1:
                self.assertEqual(d, 2)
            else:
                self.assertEqual(d, 0)

    def test_xor_self_composition_is_parity4(self):
        self.assertEqual(compose(0b0110, 0b0110), family(4, "parity"))

    def test_and_self_composition(self):
        self.assertEqual(compose(0b1000, 0b1000), family(4, "and"))

    def test_mixed_composition(self):
        out = compose_mixed(0b1000, [(0b0110, 2), (family(3, "parity"), 3)])
        # AND of parity2 and parity3: weight 2*4
        self.assertEqual(weight(out), 8)

    def test_literal_restriction(self):
        self.assertTrue(all(has_literal_restriction(f, 2)
                            for f in range(16) if f not in (0, 15)))
        self.assertFalse(has_literal_restriction(0, 3))
        self.assertEqual(
            sum(has_literal_restriction(f, 3) for f in range(256)), 254)


class TestLeafSize(unittest.TestCase):
    def test_leaf_distribution_n3(self):
        sizes = leaf_sizes(3)
        self.assertEqual(sorted(Counter(sizes).items()),
                         [(1, 8), (2, 24), (3, 64), (4, 30),
                          (5, 80), (6, 32), (8, 16), (10, 2)])

    def test_parity3_leaf10(self):
        self.assertEqual(leaf_sizes(3)[family(3, "parity")], 10)

    def test_leaf_at_most_2_pow_depth(self):
        sizes = leaf_sizes(3)
        for f in range(256):
            self.assertLessEqual(sizes[f], 2 ** depth_of(f, L3))


class TestAblationsAndFamilies(unittest.TestCase):
    def test_monotone_no_penalty_n3(self):
        levels = depth_levels(3, 6, base=positive_literals(3))
        mono = [f for f in range(256) if is_monotone(f, 3)]
        self.assertEqual(len(mono), 20)
        for f in mono:
            self.assertEqual(depth_of(f, levels), depth_of(f, L3))

    def test_not_gate_penalty_at_most_1(self):
        levels = depth_levels(3, 7, base=positive_literals(3),
                              ops=("and", "or", "not"))
        penalties = Counter(depth_of(f, levels) - depth_of(f, L3)
                            for f in range(256))
        self.assertEqual(penalties, {0: 87, 1: 169})

    def test_no_constants_only_constants_change(self):
        levels = depth_levels(3, 5, constants=False)
        for f in range(256):
            expected = depth_of(f, L3) + (1 if f in (0, 255) else 0)
            self.assertEqual(depth_of(f, levels), expected)

    def test_families_n3(self):
        self.assertEqual(depth_of(family(3, "and"), L3), 2)
        self.assertEqual(depth_of(family(3, "maj"), L3), 3)
        self.assertEqual(depth_of(family(3, "exact1"), L3), 4)
        self.assertEqual(depth_of(mux_table(), L3), 2)

    def test_sensitivity_extremal(self):
        ext = [f for f in range(256) if depth_of(f, L3) == 4]
        self.assertTrue(all(sensitivity(f, 3) == 3 for f in ext))

    def test_counting_bound(self):
        self.assertEqual(counting_bound_depth(4), 1)
        self.assertGreaterEqual(counting_bound_depth(16), 10)

    def test_literals_depth0(self):
        for t in literals(3):
            self.assertEqual(depth_of(t, L3), 0)


if __name__ == "__main__":
    unittest.main()

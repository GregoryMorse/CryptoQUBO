import itertools
import unittest

from sat_qubo.factoring_qubo import find_valid_bases
from sat_qubo.modular_qubo import (
    gap_free_subset_sum_bases,
    lift_complete_integer_basis,
    nearest_gap_free_subset_sum_bases,
)
from scripts.probe_prime_maxleading_radix_cores import (
    maximal_leading_one_complete_bases,
)


def equation_operand_cover(modulus, value):
    return {
        x
        for x in range(modulus)
        if any(x * y % modulus == value % modulus for y in range(modulus))
    }


class ValidBasisTests(unittest.TestCase):
    def test_complete_basis_lift_covers_the_whole_doubling_band(self):
        source = (1, 6, 12, 1, 1, 1, 1)
        for target in range(24, 47):
            lifted = lift_complete_integer_basis(source, target)
            reachable = {0}
            for weight in lifted:
                reachable |= {value + weight for value in tuple(reachable)}
            self.assertTrue(set(range(target + 1)) <= reachable)
            self.assertEqual(sum(lifted), target)

    def test_complete_basis_lift_rejects_a_gap_or_distant_target(self):
        with self.assertRaises(ValueError):
            lift_complete_integer_basis((1, 4), 6)
        with self.assertRaises(ValueError):
            lift_complete_integer_basis((1, 2, 4), 16)

    def test_best_first_nearest_bases_match_exhaustive_order(self):
        total = 23
        width = 6
        source = (1, 1, 2, 4, 7, 9)
        expected = sorted(
            gap_free_subset_sum_bases(total, width),
            key=lambda basis: (
                sum(
                    abs(19 * weight - 23 * source_weight)
                    for weight, source_weight in zip(basis, source)
                ),
                basis,
            ),
        )[:20]
        actual = nearest_gap_free_subset_sum_bases(
            total,
            width,
            source,
            source_scale=19,
            target_scale=23,
            limit=20,
        )
        self.assertEqual(expected, list(actual))

    def test_p83_maximal_leading_one_family_is_tiny_and_contains_core(self):
        leading, bases = maximal_leading_one_complete_bases(83, 9)
        self.assertEqual(leading, 5)
        self.assertEqual(len(bases), 20)
        self.assertIn((1, 1, 1, 1, 1, 6, 11, 21, 40), bases)

    def test_p89_forward_family_has_six_bases(self):
        leading, bases = maximal_leading_one_complete_bases(89, 9)
        self.assertEqual(leading, 5)
        self.assertEqual(len(bases), 6)

    def test_requested_regeneration_bases_are_generated_early(self):
        cases = (
            (43, 1, (1, 1, 2, 3, 5, 10, 21), 100),
            (47, 1, (1, 1, 1, 3, 6, 12, 23), 10),
            (49, 1, (1, 1, 2, 4, 8, 16, 17), 150),
            (49, 7, (1, 1, 2, 3, 7, 14, 21), 10),
            (53, 1, (1, 1, 1, 2, 4, 8, 16, 20), 200),
            (64, 4, (1, 1, 1, 1, 2, 2, 8, 16, 32), 2_500),
            (64, 8, (1, 1, 3, 3, 8, 16, 32), 250),
            (64, 16, (1, 1, 2, 4, 8, 16, 32), 5),
            (64, 32, (1, 2, 4, 8, 16, 32), 5),
            (81, 1, (1, 1, 1, 1, 3, 6, 11, 24, 33), 2_500),
            (81, 27, (1, 2, 3, 6, 9, 18, 27, 54), 5),
            (128, 1, (1, 2, 4, 8, 16, 32, 64, 64), 10),
            # Same seven-variable count as the supplied nonsorted modular
            # basis (42, 52, 56, 16, 32, 64, 29).
            (128, 1, (1, 2, 4, 8, 16, 32, 64), 5),
        )

        for modulus, value, expected, search_limit in cases:
            with self.subTest(modulus=modulus, value=value):
                cover = equation_operand_cover(modulus, value)
                generated = itertools.islice(
                    find_valid_bases(
                        modulus, len(expected), cover=cover, nowrap=False
                    ),
                    search_limit,
                )
                self.assertIn(expected, generated)

    def test_every_emitted_basis_covers_the_requested_residues(self):
        modulus = 49
        cover = equation_operand_cover(modulus, 7)
        for basis in itertools.islice(
            find_valid_bases(modulus, 7, cover=cover, nowrap=False), 500
        ):
            reachable = {0}
            for coefficient in basis:
                reachable |= {
                    (value + coefficient) % modulus for value in tuple(reachable)
                }
            self.assertTrue(cover <= reachable)

    def test_zero_bit_basis_handles_only_zero(self):
        self.assertEqual([()], list(find_valid_bases(17, 0, {0}, nowrap=False)))
        self.assertEqual([], list(find_valid_bases(17, 0, {1}, nowrap=False)))


if __name__ == "__main__":
    unittest.main()

import itertools
import unittest

from sat_qubo.multiplication_qubo import (
    ExistentialBandRadixMultiplicationProblem,
    ExistentialRadixMultiplicationProblem,
    coefficient_two_full_adder_qubo,
    coefficient_two_product_full_adder_qubo,
    evaluate_qubo_encoding,
    folded_product_basis,
    make_product_full_adder_relation,
    make_coefficient_two_full_adder_relation,
    make_rectangular_multiplication_relation,
    odd_exact_width_basis,
    partial_product_output_basis,
    partial_product_radix_qubo,
    product_full_adder_qubo,
    split_msb_basis,
    specialize_fixed_output_qubo,
    two_by_k_carry_qubo,
    two_by_k_direct_qubo_coefficients,
    two_by_k_multiplication_carry_masks,
    verify_two_by_k_tile_certificate,
)
from sat_qubo.qubo_encoding import check_encoding
from compiler.multiplication_qubo import (
    serial_multiplication_carry_values,
    serial_multiplication_carry_widths,
    two_by_four_three_aux_qubo,
    two_by_four_four_aux_qubo,
    two_by_three_two_aux_qubo,
    two_by_five_five_aux_qubo,
    three_by_three_four_aux_qubo,
    three_by_three_five_aux_qubo,
    three_by_four_composed_qubo,
    three_by_four_eight_aux_qubo,
    three_by_four_seven_aux_qubo,
)


class TwoByKMultiplicationQuboTests(unittest.TestCase):
    def test_coefficient_two_product_full_adder_is_exact(self):
        encoding = coefficient_two_product_full_adder_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (6, 3))
        self.assertEqual(max(map(abs, encoding.coefficients)), 2)
        self.assertEqual(len(encoding.substitutions), 3)
        self.assertTrue(
            check_encoding(
                encoding.coefficients,
                make_product_full_adder_relation(),
                encoding.n,
                encoding.nsubs,
            )
        )

    def test_coefficient_two_full_adder_is_exact(self):
        encoding = coefficient_two_full_adder_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (6, 0))
        self.assertEqual(max(map(abs, encoding.coefficients)), 2)
        self.assertEqual(
            sum(value != 0 for value in encoding.coefficients), 20
        )
        self.assertTrue(
            check_encoding(
                encoding.coefficients,
                make_coefficient_two_full_adder_relation(),
                encoding.n,
                encoding.nsubs,
            )
        )

    def test_product_full_adder_is_zero_auxiliary(self):
        encoding = product_full_adder_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (6, 0))
        self.assertEqual(max(map(abs, encoding.coefficients)), 10)
        self.assertEqual(
            sum(value != 0 for value in encoding.coefficients), 19
        )
        self.assertTrue(
            check_encoding(
                encoding.coefficients,
                make_product_full_adder_relation(),
                encoding.n,
                encoding.nsubs,
            )
        )

    def test_partial_product_radix_qubo_is_complete_and_small(self):
        for first_bits, second_bits in ((2, 3), (3, 3)):
            problem, encoding = partial_product_radix_qubo(
                first_bits, second_bits
            )
            self.assertEqual(encoding.nsubs, 0)
            self.assertEqual(
                problem.output_basis,
                partial_product_output_basis(first_bits, second_bits),
            )
            self.assertEqual(
                encoding.n,
                first_bits + second_bits + first_bits * second_bits,
            )
            self.assertEqual(max(map(abs, encoding.coefficients)), 3)
            zero_semantics = set()
            for original in itertools.product((0, 1), repeat=problem.n):
                energy = evaluate_qubo_encoding(
                    encoding.coefficients, original, ()
                )
                self.assertGreaterEqual(energy, 0)
                if energy == 0:
                    self.assertTrue(problem.is_valid(original))
                    zero_semantics.add(problem.values(original))
            self.assertEqual(
                zero_semantics, set(problem.semantic_groups())
            )
    def test_redundant_radix_multiplication_groups_exact_products(self):
        problem = ExistentialRadixMultiplicationProblem(
            3, 2, (1, 1, 2), (1, 2), (1, 1, 2, 4)
        )
        self.assertEqual(problem.n, 9)
        self.assertEqual(len(problem.semantic_groups()), 12)
        self.assertGreater(len(problem.semantic_groups()[(1, 2, 2)]), 1)
        for semantic, rows in problem.semantic_groups().items():
            self.assertTrue(rows)
            self.assertTrue(all(problem.is_valid(row) for row in rows))
            self.assertTrue(all(problem.values(row) == semantic for row in rows))

    def test_exact_width_odd_band_is_target_uniform_and_canonical(self):
        first_offset, first_basis = odd_exact_width_basis(4, (1, 1, 1))
        second_offset, second_basis = odd_exact_width_basis(4, (1, 2))
        output_basis = tuple(1 << shift for shift in range(8))
        problem = ExistentialBandRadixMultiplicationProblem(
            first_offset,
            15,
            2,
            second_offset,
            15,
            2,
            first_basis,
            second_basis,
            output_basis,
        )
        self.assertEqual(first_offset, 9)
        self.assertEqual(first_basis, (2, 2, 2))
        self.assertEqual(problem.first_values, (9, 11, 13, 15))
        self.assertEqual(problem.second_values, (9, 11, 13, 15))
        self.assertEqual(len(problem.semantic_groups()), 16)
        self.assertEqual(problem.n, 13)
        for semantic, rows in problem.semantic_groups().items():
            self.assertTrue(rows)
            self.assertTrue(all(problem.is_valid(row) for row in rows))
            self.assertTrue(all(problem.values(row) == semantic for row in rows))
            # The binary output is unique even when an input radix is
            # redundant, so fixing it to N cannot discard all witnesses.
            self.assertEqual(len({row[-8:] for row in rows}), 1)

    def test_odd_exact_width_basis_rejects_gaps_and_overflow(self):
        self.assertEqual(odd_exact_width_basis(5), (17, (2, 4, 8)))
        with self.assertRaises(ValueError):
            odd_exact_width_basis(4, (1, 3))
        with self.assertRaises(ValueError):
            odd_exact_width_basis(4, (1, 1, 2))

    def test_fixed_output_specialization_preserves_qubo_order(self):
        # Q = x + 2y + 3z + 4xy + 5xz + 6yz + 7.
        self.assertEqual(
            specialize_fixed_output_qubo(
                (1, 2, 3, 4, 5, 6, 7), 2, (1,)
            ),
            (6, 8, 4, 10),
        )

    def test_width_four_split_radix_recurrence_covers_full_product(self):
        problem = ExistentialRadixMultiplicationProblem(
            15,
            15,
            split_msb_basis(4),
            (1, 2, 4, 8),
            folded_product_basis(4),
        )
        self.assertEqual(problem.n, 17)
        self.assertEqual(len(problem.semantic_groups()), 256)
        self.assertTrue(problem.semantic_groups()[(15, 15, 225)])

    def test_split_and_folded_radix_recurrences(self):
        for bits in range(2, 9):
            maximum = (1 << bits) - 1
            for split in range(1, 1 << (bits - 1)):
                basis = split_msb_basis(bits, split)
                self.assertEqual(len(basis), bits + 1)
                self.assertEqual(sum(basis), maximum)
                represented = {
                    sum(bit * weight for bit, weight in zip(row, basis))
                    for row in itertools.product((0, 1), repeat=len(basis))
                }
                self.assertEqual(represented, set(range(maximum + 1)))

            product_basis = folded_product_basis(bits)
            self.assertEqual(len(product_basis), 2 * bits)
            self.assertEqual(sum(product_basis), maximum * maximum)
            fold = maximum - 1
            self.assertEqual(
                product_basis,
                tuple(1 << shift for shift in range(bits))
                + tuple(fold << shift for shift in range(bits)),
            )

    def test_unit_split_maximizes_tight_factor_representation_product(self):
        # With n+1 positive weights summing to 2**n-1, the endpoint values
        # have one representation.  Integer AM-GM therefore bounds the
        # remaining distribution by two 3s and otherwise 2s.  The unit split
        # attains that bound at every checked width.
        for bits in range(2, 9):
            basis = split_msb_basis(bits)
            counts = []
            for value in range(1 << bits):
                counts.append(sum(
                    sum(bit * weight for bit, weight in zip(row, basis))
                    == value
                    for row in itertools.product((0, 1), repeat=len(basis))
                ))
            self.assertEqual(counts.count(1), 2)
            self.assertEqual(counts.count(3), 2)
            self.assertEqual(counts.count(2), (1 << bits) - 4)

    def test_compact_two_by_three_and_two_by_five_certificates(self):
        cases = (
            (two_by_three_two_aux_qubo(), 3, 2, 63, 68),
            (two_by_five_five_aux_qubo(), 5, 5, 4067, 144),
        )
        for encoding, width, auxiliaries, maximum, nonzeros in cases:
            self.assertEqual((encoding.n, encoding.nsubs), (2 * (width + 2), auxiliaries))
            self.assertEqual(max(map(abs, encoding.coefficients)), maximum)
            self.assertEqual(
                sum(value != 0 for value in encoding.coefficients), nonzeros
            )
            self.assertTrue(
                check_encoding(
                    encoding.coefficients,
                    make_rectangular_multiplication_relation(2, width),
                    encoding.n,
                    encoding.nsubs,
                )
            )

    def test_three_auxiliary_two_by_four_certificate(self):
        encoding = two_by_four_three_aux_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (12, 3))
        self.assertEqual(max(map(abs, encoding.coefficients)), 185)
        self.assertEqual(
            sum(value != 0 for value in encoding.coefficients), 103
        )
        self.assertTrue(
            check_encoding(
                encoding.coefficients,
                make_rectangular_multiplication_relation(2, 4),
                encoding.n,
                encoding.nsubs,
            )
        )

    def test_four_auxiliary_two_by_four_certificate(self):
        encoding = two_by_four_four_aux_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (12, 4))
        self.assertEqual(max(map(abs, encoding.coefficients)), 28)
        self.assertEqual(
            sum(value != 0 for value in encoding.coefficients), 91
        )
        self.assertTrue(
            check_encoding(
                encoding.coefficients,
                make_rectangular_multiplication_relation(2, 4),
                encoding.n,
                encoding.nsubs,
            )
        )

    def test_serial_carry_scaffold_counts_and_reconstructs_products(self):
        self.assertEqual(serial_multiplication_carry_widths(2, 4), (1, 2, 2))
        self.assertEqual(serial_multiplication_carry_widths(3, 4), (2, 3, 3))
        self.assertEqual(serial_multiplication_carry_widths(3, 3), (2, 3))

        for first_bits, second_bits in ((2, 4), (3, 3), (3, 4)):
            widths = serial_multiplication_carry_widths(
                first_bits, second_bits
            )
            for left in range(1 << first_bits):
                for right in range(1 << second_bits):
                    values = serial_multiplication_carry_values(
                        first_bits, second_bits, left, right
                    )
                    position = 0
                    carry = 0
                    for column, width in enumerate(widths):
                        expected = (
                            left * ((right >> column) & 1) + carry
                        ) >> 1
                        observed = sum(
                            values[position + bit] << bit
                            for bit in range(width)
                        )
                        self.assertEqual(observed, expected)
                        carry = observed
                        position += width

    def test_width_independent_tile_certificate(self):
        self.assertTrue(verify_two_by_k_tile_certificate())

    def test_dimensions_and_integral_coefficients(self):
        for second_bits in range(2, 8):
            encoding = two_by_k_carry_qubo(second_bits)
            total = encoding.n + encoding.nsubs
            self.assertEqual(encoding.n, 2 * (second_bits + 2))
            self.assertEqual(encoding.nsubs, 2 * second_bits - 3)
            self.assertEqual(
                len(encoding.coefficients), total * (total + 1) // 2 + 1
            )
            self.assertEqual(len(encoding.substitutions), encoding.nsubs)
            self.assertTrue(all(isinstance(value, int) for value in encoding.coefficients))

    def test_direct_coefficient_api(self):
        for second_bits in range(2, 9):
            self.assertEqual(
                two_by_k_direct_qubo_coefficients(second_bits),
                two_by_k_carry_qubo(second_bits).coefficients,
            )

        # Coefficient generation itself is polynomial and does not materialize
        # an exponential-width truth-table integer.
        for second_bits in (12, 16, 32, 64):
            coefficients = two_by_k_direct_qubo_coefficients(second_bits)
            total = 4 * second_bits + 1
            self.assertEqual(len(coefficients), total * (total + 1) // 2 + 1)

    def test_carry_masks_are_zero_energy_witnesses(self):
        for second_bits in range(2, 7):
            encoding = two_by_k_carry_qubo(second_bits)
            relation = make_rectangular_multiplication_relation(2, second_bits)
            product_bits = second_bits + 2
            for first in range(4):
                for second in range(1 << second_bits):
                    row = int(
                        f"{first:02b}{second:0{second_bits}b}"
                        f"{first * second:0{product_bits}b}",
                        2,
                    )
                    original = tuple(
                        (row >> shift) & 1
                        for shift in reversed(range(encoding.n))
                    )
                    auxiliary = tuple(
                        (mask >> row) & 1 for mask in encoding.substitutions
                    )
                    self.assertTrue(relation(*original))
                    self.assertEqual(
                        evaluate_qubo_encoding(
                            encoding.coefficients, original, auxiliary
                        ),
                        0,
                    )

    def test_complete_ideal_qubo_small_widths(self):
        # This enumerates every original and auxiliary assignment, not only the
        # constructed zero witnesses.  k=4 already checks 2**17 lifted rows.
        for second_bits in range(2, 5):
            encoding = two_by_k_carry_qubo(second_bits)
            self.assertTrue(
                check_encoding(
                    encoding.coefficients,
                    make_rectangular_multiplication_relation(2, second_bits),
                    encoding.n,
                    encoding.nsubs,
                )
            )

    def test_rejects_unsupported_width(self):
        with self.assertRaises(ValueError):
            two_by_k_carry_qubo(1)
        with self.assertRaises(ValueError):
            two_by_k_multiplication_carry_masks(1)

    def test_five_auxiliary_three_by_three_certificate(self):
        encoding = three_by_three_five_aux_qubo()
        self.assertEqual(encoding.n, 12)
        self.assertEqual(encoding.nsubs, 5)
        self.assertEqual(max(map(abs, encoding.coefficients)), 312)
        self.assertTrue(
            check_encoding(
                encoding.coefficients,
                make_rectangular_multiplication_relation(3, 3),
                encoding.n,
                encoding.nsubs,
            )
        )

    def test_four_auxiliary_three_by_three_certificate(self):
        encoding = three_by_three_four_aux_qubo()
        self.assertEqual(encoding.n, 12)
        self.assertEqual(encoding.nsubs, 4)
        self.assertEqual(max(map(abs, encoding.coefficients)), 268)
        self.assertEqual(
            sum(value != 0 for value in encoding.coefficients), 119
        )
        self.assertTrue(
            check_encoding(
                encoding.coefficients,
                make_rectangular_multiplication_relation(3, 3),
                encoding.n,
                encoding.nsubs,
            )
        )

    def test_composed_nine_auxiliary_three_by_four_certificate(self):
        encoding = three_by_four_composed_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (14, 9))
        relation = make_rectangular_multiplication_relation(3, 4)
        for first in range(8):
            for second in range(16):
                row = int(
                    f"{first:03b}{second:04b}{first * second:07b}", 2
                )
                original = tuple(
                    (row >> shift) & 1
                    for shift in reversed(range(encoding.n))
                )
                auxiliary = tuple(
                    (mask >> row) & 1 for mask in encoding.substitutions
                )
                self.assertTrue(relation(*original))
                self.assertEqual(
                    evaluate_qubo_encoding(
                        encoding.coefficients, original, auxiliary
                    ),
                    0,
                )

    def test_learned_eight_auxiliary_three_by_four_certificate(self):
        encoding = three_by_four_eight_aux_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (14, 8))
        self.assertEqual(max(map(abs, encoding.coefficients)), 13130)
        self.assertEqual(
            sum(value != 0 for value in encoding.coefficients), 229
        )
        relation = make_rectangular_multiplication_relation(3, 4)
        for first in range(8):
            for second in range(16):
                row = int(
                    f"{first:03b}{second:04b}{first * second:07b}", 2
                )
                original = tuple(
                    (row >> shift) & 1
                    for shift in reversed(range(encoding.n))
                )
                auxiliary = tuple(
                    (mask >> row) & 1 for mask in encoding.substitutions
                )
                self.assertTrue(relation(*original))
                self.assertEqual(
                    evaluate_qubo_encoding(
                        encoding.coefficients, original, auxiliary
                    ),
                    0,
                )

    def test_learned_seven_auxiliary_three_by_four_certificate(self):
        encoding = three_by_four_seven_aux_qubo()
        self.assertEqual((encoding.n, encoding.nsubs), (14, 7))
        self.assertEqual(max(map(abs, encoding.coefficients)), 318412)
        self.assertEqual(
            sum(value != 0 for value in encoding.coefficients), 217
        )
        relation = make_rectangular_multiplication_relation(3, 4)
        for first in range(8):
            for second in range(16):
                row = int(
                    f"{first:03b}{second:04b}{first * second:07b}", 2
                )
                original = tuple(
                    (row >> shift) & 1
                    for shift in reversed(range(encoding.n))
                )
                auxiliary = tuple(
                    (mask >> row) & 1 for mask in encoding.substitutions
                )
                self.assertTrue(relation(*original))
                self.assertEqual(
                    evaluate_qubo_encoding(
                        encoding.coefficients, original, auxiliary
                    ),
                    0,
                )


if __name__ == "__main__":
    unittest.main()

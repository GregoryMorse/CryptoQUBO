import unittest

from compiler.atom_qubo import qubo_features, verify_atom_qubo_encoding
from compiler.range_qubo import (
    binary_prefix_four_set_bit_trade_core,
    binary_prefix_sparse_qubo,
    binary_prefix_nested_qubo,
    binary_range_consecutive_product_qubo,
    binary_range_direct_qubo,
    binary_range_dyadic_blocks,
    binary_range_nested_endpoint_qubo,
    binary_range_sparse_endpoint_qubo,
)


class BinaryRangeQuboTests(unittest.TestCase):
    def test_sparse_prefix_formula_through_ten_bits(self):
        for bits in range(1, 11):
            limit = 1 << bits
            for cutoff in range(1, limit + 1):
                positions = tuple(
                    position for position in range(bits - 1, -1, -1)
                    if (cutoff >> position) & 1
                )
                supported = (
                    cutoff == limit
                    or len(positions) <= 3
                    or all(
                        positions[index] == positions[index + 1] + 1
                        for index in range(1, len(positions) - 1)
                    )
                )
                if not supported:
                    continue
                with self.subTest(bits=bits, cutoff=cutoff):
                    encoding = binary_prefix_sparse_qubo(bits, cutoff)
                    table = tuple(value < cutoff for value in range(limit))
                    self.assertEqual(
                        verify_atom_qubo_encoding(table, encoding),
                        (True, "verified"),
                    )

    def test_sparse_prefix_width_pattern(self):
        for cutoff in range(1, 65):
            positions = tuple(
                position for position in range(5, -1, -1)
                if (cutoff >> position) & 1
            )
            supported = (
                cutoff == 64
                or len(positions) <= 3
                or all(
                    positions[index] == positions[index + 1] + 1
                    for index in range(1, len(positions) - 1)
                )
            )
            if not supported:
                continue
            encoding = binary_prefix_sparse_qubo(6, cutoff)
            if cutoff == 64:
                expected = 0
            elif len(positions) <= 2:
                expected = 0
            elif len(positions) == 3:
                expected = 1
            else:
                expected = (len(positions) - 1).bit_length() - 1
            self.assertEqual(encoding.auxiliary_count, expected)

    def test_sparse_prefix_rejects_nonrun_dense_cutoff(self):
        with self.assertRaises(ValueError):
            binary_prefix_sparse_qubo(6, 27)

    def test_sparse_endpoint_composition_through_four_bits(self):
        for bits in range(1, 5):
            limit = 1 << bits
            for lower in range(limit):
                for upper in range(lower, limit):
                    try:
                        encoding = binary_range_sparse_endpoint_qubo(
                            bits, lower, upper
                        )
                    except ValueError:
                        continue
                    with self.subTest(
                        bits=bits, lower=lower, upper=upper
                    ):
                        table = tuple(
                            lower <= value <= upper for value in range(limit)
                        )
                        self.assertEqual(
                            verify_atom_qubo_encoding(table, encoding),
                            (True, "verified"),
                        )

    def test_sparse_endpoint_shares_an_auxiliary(self):
        encoding = binary_range_sparse_endpoint_qubo(6, 1, 62)
        self.assertEqual(encoding.auxiliary_count, 3)
        self.assertIn("shared 1 labels", encoding.message)
        table = tuple(1 <= value <= 62 for value in range(64))
        self.assertEqual(
            verify_atom_qubo_encoding(table, encoding),
            (True, "verified"),
        )

    def test_nested_prefix_covers_every_six_bit_cutoff(self):
        for cutoff in range(1, 65):
            encoding = binary_prefix_nested_qubo(6, cutoff)
            table = tuple(value < cutoff for value in range(64))
            self.assertEqual(
                verify_atom_qubo_encoding(table, encoding),
                (True, "verified"),
            )

    def test_nested_endpoint_formula_covers_every_four_bit_range(self):
        for lower in range(16):
            for upper in range(lower, 16):
                encoding = binary_range_nested_endpoint_qubo(
                    4, lower, upper
                )
                table = tuple(lower <= value <= upper for value in range(16))
                self.assertEqual(
                    verify_atom_qubo_encoding(table, encoding),
                    (True, "verified"),
                )

    def test_symbolic_four_set_bit_trade_cores_through_ten_bits(self):
        for bits in range(4, 11):
            for cutoff in range(1, 1 << bits):
                if cutoff.bit_count() != 4:
                    continue
                positions = tuple(
                    position for position in range(bits)
                    if (cutoff >> position) & 1
                )
                bottom_three_consecutive = (
                    positions[1] == positions[0] + 1
                    and positions[2] == positions[1] + 1
                )
                if bottom_three_consecutive:
                    with self.assertRaises(ValueError):
                        binary_prefix_four_set_bit_trade_core(bits, cutoff)
                    self.assertEqual(
                        binary_prefix_sparse_qubo(
                            bits, cutoff
                        ).auxiliary_count,
                        1,
                    )
                    continue
                core = binary_prefix_four_set_bit_trade_core(bits, cutoff)
                self.assertIn(len(core), (3, 7))
                multiplicities = {}
                for true_side, invalid_side in core:
                    self.assertTrue(all(row < cutoff for row in true_side))
                    self.assertTrue(any(
                        row >= cutoff for row in invalid_side
                    ))
                    true_moment = [0] * len(qubo_features((0,) * bits))
                    invalid_moment = [0] * len(true_moment)
                    for row in true_side:
                        features = qubo_features(tuple(
                            (row >> (bits - 1 - index)) & 1
                            for index in range(bits)
                        ))
                        true_moment = [
                            total + value
                            for total, value in zip(true_moment, features)
                        ]
                        multiplicities[row] = multiplicities.get(row, 0) + 1
                    for row in invalid_side:
                        features = qubo_features(tuple(
                            (row >> (bits - 1 - index)) & 1
                            for index in range(bits)
                        ))
                        invalid_moment = [
                            total + value
                            for total, value in zip(invalid_moment, features)
                        ]
                    self.assertEqual(true_moment, invalid_moment)
                self.assertEqual(len(core) % 2, 1)
                self.assertTrue(all(
                    multiplicity % 2 == 0
                    for multiplicity in multiplicities.values()
                ))
                self.assertEqual(
                    binary_prefix_nested_qubo(
                        bits, cutoff
                    ).auxiliary_count,
                    2,
                )

    def test_canonical_dyadic_cover(self):
        self.assertEqual(
            binary_range_dyadic_blocks(6, 5, 10),
            ((5, 6), (3, 5), (4, 5), (10, 6)),
        )
        self.assertEqual(binary_range_dyadic_blocks(6, 0, 63), ((0, 0),))

    def test_every_range_through_five_bits(self):
        for bits in range(1, 6):
            limit = 1 << bits
            for lower in range(limit):
                for upper in range(lower, limit):
                    with self.subTest(bits=bits, lower=lower, upper=upper):
                        encoding = binary_range_direct_qubo(
                            bits, lower, upper
                        )
                        table = tuple(
                            lower <= value <= upper for value in range(limit)
                        )
                        self.assertEqual(
                            verify_atom_qubo_encoding(table, encoding),
                            (True, "verified"),
                        )
                        self.assertEqual(
                            encoding.auxiliary_count,
                            len(binary_range_dyadic_blocks(
                                bits, lower, upper
                            )) - 1,
                        )
                        if bits >= 2:
                            self.assertLessEqual(
                                encoding.auxiliary_count, 2 * bits - 3
                            )
                        self.assertLessEqual(
                            max(map(abs, encoding.coefficients)), bits
                        )

    def test_every_consecutive_product_range_through_five_bits(self):
        for bits in range(1, 6):
            limit = 1 << bits
            for lower in range(limit):
                for upper in range(lower, limit):
                    with self.subTest(bits=bits, lower=lower, upper=upper):
                        encoding = binary_range_consecutive_product_qubo(
                            bits, lower, upper
                        )
                        table = tuple(
                            lower <= value <= upper for value in range(limit)
                        )
                        self.assertEqual(
                            verify_atom_qubo_encoding(table, encoding),
                            (True, "verified"),
                        )
                        length = upper - lower + 1
                        expected = (
                            0
                            if length in (1, limit)
                            else (length - 1).bit_length() - 1
                        )
                        self.assertEqual(
                            encoding.auxiliary_count, expected
                        )

    def test_consecutive_product_examples(self):
        encoding = binary_range_consecutive_product_qubo(6, 5, 10)
        self.assertEqual(encoding.auxiliary_count, 2)
        encoding = binary_range_consecutive_product_qubo(6, 1, 62)
        self.assertEqual(encoding.auxiliary_count, 5)

    def test_six_bit_corner_exclusion_baseline(self):
        encoding = binary_range_direct_qubo(6, 1, 62)
        self.assertEqual(encoding.auxiliary_count, 9)
        self.assertLessEqual(max(map(abs, encoding.coefficients)), 6)


if __name__ == "__main__":
    unittest.main()

import unittest
from pathlib import Path

from sat_qubo.block_multiplication_qubo import (
    RadixMultiplicationTile,
    carry_save_crt_factoring_bqm,
    carry_save_crt_witness,
    carry_save_catalog_crt_factoring_bqm,
    carry_save_catalog_crt_witness,
    carry_save_karatsuba_factoring_bqm,
    carry_save_karatsuba_witness,
    coefficient_two_ported_serial_factoring_bqm,
    coefficient_two_serial_factoring_bqm,
    coefficient_two_serial_witness,
    high_band_radix_factoring_bqm,
    high_band_radix_witness,
    radix_block_factoring_bqm,
    radix_block_witness,
)


class BlockMultiplicationQuboTests(unittest.TestCase):
    def test_catalog_crt_sparse_adapters_preserve_compact_leaves(self):
        left, right = 2939, 3343
        bqm, metadata = carry_save_catalog_crt_factoring_bqm(
            left * right, 12, 12, (15, 17, 31, 41, 64)
        )
        witness = carry_save_catalog_crt_witness(metadata, left, right)
        self.assertEqual(set(witness), set(bqm.variables))
        self.assertAlmostEqual(bqm.energy(witness), 0.0)
        self.assertLessEqual(len(bqm.variables), 950)
        self.assertLessEqual(
            max(map(abs, bqm.linear.values()), default=0), 64
        )
        self.assertLessEqual(
            max(map(abs, bqm.quadratic.values()), default=0), 64
        )
        self.assertLessEqual(
            max((bqm.degree(v) for v in bqm.variables), default=0), 12
        )

    def test_sparse_crt_backend_is_exact_bounded_and_ported(self):
        left, right = 2939, 3343
        bqm, metadata = carry_save_crt_factoring_bqm(
            left * right, 12, 12, (15, 17, 31, 41, 64)
        )
        witness = carry_save_crt_witness(metadata, left, right)
        self.assertEqual(set(witness), set(bqm.variables))
        self.assertAlmostEqual(bqm.energy(witness), 0.0)
        self.assertLessEqual(
            max(map(abs, bqm.linear.values()), default=0), 7
        )
        self.assertLessEqual(
            max(map(abs, bqm.quadratic.values()), default=0), 4
        )
        self.assertLessEqual(
            max((bqm.degree(v) for v in bqm.variables), default=0), 9
        )

    def test_carry_save_karatsuba_is_complete_bounded_and_ported(self):
        for left, right, basecase in (
            (5, 7, 2),
            (7, 11, 2),
            (11, 13, 2),
            (2939, 3343, 6),
        ):
            bqm, metadata = carry_save_karatsuba_factoring_bqm(
                left * right,
                left.bit_length(),
                right.bit_length(),
                basecase=basecase,
            )
            witness = carry_save_karatsuba_witness(
                metadata, left, right
            )
            self.assertEqual(set(witness), set(bqm.variables))
            self.assertAlmostEqual(bqm.energy(witness), 0.0)
            self.assertLessEqual(
                max(map(abs, bqm.linear.values()), default=0), 7
            )
            self.assertLessEqual(
                max(map(abs, bqm.quadratic.values()), default=0), 4
            )
            self.assertLessEqual(
                max((bqm.degree(v) for v in bqm.variables), default=0), 9
            )

    def test_coefficient_two_factor_ports_preserve_bound_and_witness(self):
        target = 4091 * 4093
        left_bits = right_bits = 12
        bqm, metadata = coefficient_two_ported_serial_factoring_bqm(
            target, left_bits, right_bits
        )
        overhead = (
            (left_bits - 2) * (right_bits - 1)
            + (right_bits - 2) * (left_bits - 1)
        )
        self.assertEqual(
            len(bqm.variables),
            5 * left_bits * right_bits - 2 * left_bits
            + right_bits - 4 + overhead,
        )
        self.assertLessEqual(
            max(
                [abs(value) for value in bqm.linear.values()]
                + [abs(value) for value in bqm.quadratic.values()]
            ),
            2,
        )
        degree = {variable: 0 for variable in bqm.variables}
        for first, second in bqm.quadratic:
            degree[first] += 1
            degree[second] += 1
        factor_variables = (
            metadata["left_variables"] + metadata["right_variables"]
        )
        self.assertLessEqual(max(degree[v] for v in factor_variables), 5)
        self.assertLessEqual(max(degree.values()), 12)
        witness = coefficient_two_serial_witness(metadata, 4091, 4093)
        self.assertEqual(set(witness), set(bqm.variables))
        self.assertAlmostEqual(bqm.energy(witness), 0.0)

    def test_coefficient_two_serial_compiler_is_sparse_and_exact(self):
        for target, left_bits, right_bits, factors in (
            (35, 3, 3, (5, 7)),
            (77, 4, 3, (11, 7)),
            (143, 4, 4, (11, 13)),
        ):
            bqm, metadata = coefficient_two_serial_factoring_bqm(
                target, left_bits, right_bits
            )
            self.assertEqual(
                len(bqm.variables),
                5 * left_bits * right_bits
                - 2 * left_bits + right_bits - 4,
            )
            self.assertLessEqual(
                max(
                    [abs(value) for value in bqm.linear.values()]
                    + [abs(value) for value in bqm.quadratic.values()]
                ),
                2,
            )
            sample = coefficient_two_serial_witness(
                metadata, *factors
            )
            self.assertEqual(set(sample), set(bqm.variables))
            self.assertAlmostEqual(bqm.energy(sample), 0.0)

            left_lower = 1 << (left_bits - 1)
            left_upper = 1 << left_bits
            right_lower = 1 << (right_bits - 1)
            right_upper = 1 << right_bits
            for left in range(left_lower | 1, left_upper, 2):
                for right in range(right_lower | 1, right_upper, 2):
                    trial = coefficient_two_serial_witness(
                        metadata, left, right
                    )
                    expected_zero = left * right == target
                    self.assertEqual(
                        abs(bqm.energy(trial)) < 1e-9,
                        expected_zero,
                    )

    @staticmethod
    def _and_tile():
        # xy - 2xz - 2yz + 3z, with z the one-bit product word.
        return RadixMultiplicationTile(
            first_minimum=0,
            first_maximum=1,
            first_step=1,
            second_minimum=0,
            second_maximum=1,
            second_step=1,
            first_basis=(1,),
            second_basis=(1,),
            output_basis=(1,),
            coefficients=(0, 0, 3, 1, -2, -2, 0),
            zero_codes={
                (0, 0): (0,),
                (0, 1): (0,),
                (1, 0): (0,),
                (1, 1): (1,),
            },
            zero_words={
                (0, 0): (0, 0, 0),
                (0, 1): (0, 1, 0),
                (1, 0): (1, 0, 0),
                (1, 1): (1, 1, 1),
            },
        )

    def test_one_bit_tiles_compose_to_exact_width_factoring_witness(self):
        tile = self._and_tile()
        bqm, metadata = radix_block_factoring_bqm(
            35, 3, 3, tile, digit_bits=1
        )
        sample = radix_block_witness(metadata, tile, 5, 7)
        self.assertAlmostEqual(bqm.energy(sample), 0.0)
        self.assertNotIn("p0", bqm.variables)
        self.assertNotIn("q0", bqm.variables)
        self.assertNotIn("p2", bqm.variables)
        self.assertNotIn("q2", bqm.variables)
        self.assertIn("p1", bqm.variables)
        self.assertIn("q1", bqm.variables)

    def test_tile_shape_must_match_digit_width(self):
        with self.assertRaisesRegex(ValueError, "full binary"):
            radix_block_factoring_bqm(
                35, 3, 3, self._and_tile(), digit_bits=2
            )

    def test_contextual_high_band_certificate_composes_exactly(self):
        root = Path(__file__).resolve().parents[1]
        tile = RadixMultiplicationTile.from_json(
            root
            / "research_results"
            / "multiplication_tiles"
            / "bounded_output_radix_polish_20260808"
            / "q9.json"
        )
        bqm, metadata = high_band_radix_factoring_bqm(
            143, 4, 4, tile
        )
        sample = high_band_radix_witness(metadata, tile, 11, 13)
        self.assertAlmostEqual(bqm.energy(sample), 0.0)
        self.assertFalse(set(bqm.variables) - set(sample))
        with self.assertRaisesRegex(ValueError, "even factor widths"):
            high_band_radix_factoring_bqm(143, 5, 4, tile)


if __name__ == "__main__":
    unittest.main()

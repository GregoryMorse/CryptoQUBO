import importlib.util
import unittest

from compiler.atom_qubo import (
    evaluate_qubo,
    local_boolean_quadratic_facets,
    synthesize_atom_qubo,
    single_false_row_consecutive_product_atom,
    validate_nonnegative_atom,
    verify_atom_qubo_encoding,
)
from compiler.multiplication_qubo import (
    make_rectangular_multiplication_relation,
)


class SingleFalseRowFormulaTests(unittest.TestCase):
    def test_two_complete_formula_through_twelve_variables(self):
        for input_count in range(2, 13):
            expected = (input_count - 1).bit_length() - 1
            limit = 1 << input_count
            table = tuple(row != limit - 1 for row in range(limit))
            atom = single_false_row_consecutive_product_atom(
                table, input_count, expected
            )
            self.assertIsNotNone(atom)
            if expected:
                self.assertIsNone(
                    single_false_row_consecutive_product_atom(
                        table, input_count, expected - 1
                    )
                )
            for row in range(limit):
                original = tuple(
                    (row >> (input_count - 1 - index)) & 1
                    for index in range(input_count)
                )
                energies = tuple(
                    atom.energy(original + tuple(
                        (label >> (expected - 1 - index)) & 1
                        for index in range(expected)
                    ))
                    for label in range(1 << expected)
                )
                self.assertGreaterEqual(min(energies), 0)
                if table[row]:
                    self.assertIn(0, energies)
                else:
                    self.assertGreaterEqual(min(energies), 1)


@unittest.skipUnless(
    importlib.util.find_spec("pysat"), "python-sat is not installed"
)
class AtomQuboSynthesisTests(unittest.TestCase):
    def test_exact_local_facet_catalogue(self):
        self.assertEqual(
            [len(local_boolean_quadratic_facets(arity)) for arity in range(1, 5)],
            [2, 4, 16, 56],
        )
        for arity in range(1, 5):
            for coefficients in local_boolean_quadratic_facets(arity):
                energies = [
                    evaluate_qubo(
                        coefficients,
                        tuple((row >> (arity - 1 - bit)) & 1 for bit in range(arity)),
                    )
                    for row in range(1 << arity)
                ]
                self.assertGreaterEqual(min(energies), 0)
                self.assertGreater(max(energies), 0)
                self.assertIn(0, energies)

    def test_all_ternary_functions_have_exact_minimum_width(self):
        counts = {0: 0, 1: 0}
        for mask in range(256):
            table = tuple(bool(mask & (1 << row)) for row in range(8))
            result = synthesize_atom_qubo(table, 3, 0, coverage_batch_size=32)
            if result.status == "sat":
                auxiliary_count = 0
            else:
                self.assertEqual(result.status, "catalog-unsat")
                self.assertTrue(result.catalog_complete)
                result = synthesize_atom_qubo(
                    table, 3, 1, coverage_batch_size=32
                )
                auxiliary_count = 1
            self.assertEqual(result.status, "sat", mask)
            self.assertEqual(
                verify_atom_qubo_encoding(table, result),
                (True, "verified"),
                mask,
            )
            counts[auxiliary_count] += 1
        self.assertEqual(counts, {0: 226, 1: 30})

    def test_sat_recovers_one_auxiliary_two_by_two_multiplier(self):
        relation = make_rectangular_multiplication_relation(2, 2)
        result = synthesize_atom_qubo(
            relation,
            8,
            1,
            max_consecutive_product_support=5,
            coverage_batch_size=256,
        )
        self.assertEqual(result.status, "sat")
        self.assertEqual(result.auxiliary_count, 1)
        self.assertLessEqual(len(result.selected_atom_indices), 16)
        self.assertEqual(
            verify_atom_qubo_encoding(relation, result), (True, "verified")
        )

    def test_range_excluding_two_cube_corners_uses_three_small_atoms(self):
        table = tuple(1 <= value <= 62 for value in range(64))
        result = synthesize_atom_qubo(
            table,
            6,
            3,
            max_consecutive_product_support=5,
            sat_conflict_budget=100_000,
            coverage_batch_size=256,
        )
        self.assertEqual(result.status, "sat")
        self.assertLessEqual(len(result.selected_atom_indices), 3)
        self.assertLessEqual(max(map(abs, result.coefficients)), 2)
        self.assertEqual(
            verify_atom_qubo_encoding(table, result), (True, "verified")
        )

    def test_balanced_atom_excludes_any_single_six_bit_row(self):
        for excluded in (0, 1, 21, 42, 62, 63):
            table = tuple(row != excluded for row in range(64))
            atom = single_false_row_consecutive_product_atom(table, 6, 2)
            self.assertIsNotNone(atom)
            result = synthesize_atom_qubo(
                table,
                6,
                2,
                max_local_arity=1,
                max_consecutive_product_support=0,
                coverage_batch_size=256,
            )
            self.assertEqual(result.status, "sat")
            self.assertEqual(len(result.selected_atom_indices), 1)
            self.assertEqual(
                verify_atom_qubo_encoding(table, result), (True, "verified")
            )

    def test_scales_to_sixteen_original_variables(self):
        relation = make_rectangular_multiplication_relation(1, 7)
        result = synthesize_atom_qubo(
            relation,
            16,
            0,
            max_local_arity=3,
            max_consecutive_product_support=0,
            coverage_batch_size=1024,
        )
        self.assertEqual(result.status, "sat")
        self.assertEqual(
            verify_atom_qubo_encoding(relation, result), (True, "verified")
        )

    def test_invalid_custom_atom_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "nonnegative"):
            validate_nonnegative_atom((0, 1, -1, 0), source="bad")


if __name__ == "__main__":
    unittest.main()

from fractions import Fraction
import importlib.util
import json
from pathlib import Path
import unittest

from sat_qubo.modular_qubo import (
    ExistentialModularMultiplicationProblem,
    ExistentialModularSquareProblem,
    RadixCarryGraph,
    _features,
    find_scaled_affine_inverse_codebook,
)
from sat_qubo.multiplication_qubo import ExistentialRadixMultiplicationProblem
from scripts.branch_modular_product_semantic_core import (
    fully_covered_lefts,
    rank_missing_lefts,
)
from scripts.branch_modular_square_semantic_core import rank_missing_inputs
from scripts.search_modular_codebook_cegar import (
    CodebookCegar,
    IncrementalSatCodebookMaster,
    operand_swap_permutation,
    scheduled_balanced_half_sizes,
)
from scripts.normalize_symmetric_codebook_checkpoint import (
    expand_swap_orbit_coefficients,
)


class ModularCodebookCegarTests(unittest.TestCase):
    def test_largest_balanced_half_size_can_be_scheduled_periodically(self):
        self.assertEqual(
            scheduled_balanced_half_sizes((3, 4, 5), 4, 3), (3, 4)
        )
        self.assertEqual(
            scheduled_balanced_half_sizes((3, 4, 5), 4, 4), (3, 4, 5)
        )
        self.assertEqual(
            scheduled_balanced_half_sizes((3, 4), 1, 3), (3, 4)
        )
        with self.assertRaisesRegex(ValueError, "cadence"):
            scheduled_balanced_half_sizes((3, 4, 5), 0, 1)

    def test_operand_swap_permutation_keeps_auxiliaries_fixed(self):
        problem = ExistentialModularMultiplicationProblem(
            5, 1, (1, 1, 2), (1, 1, 2)
        )
        self.assertEqual(
            operand_swap_permutation(problem, 2),
            (3, 4, 5, 0, 1, 2, 6, 7),
        )
        permutation = operand_swap_permutation(problem)
        solver = CodebookCegar(
            problem, coordinate_symmetry_permutations=(permutation,)
        )
        reduced = tuple(range(len(solver.feature_orbits)))
        self.assertEqual(
            solver.expand_coefficients(reduced),
            expand_swap_orbit_coefficients(problem, reduced),
        )

    def test_operand_swap_permutation_rejects_unequal_radices(self):
        problem = ExistentialModularMultiplicationProblem(
            5, 1, (1, 1, 2), (1, 2, 2)
        )
        with self.assertRaisesRegex(ValueError, "identical radices"):
            operand_swap_permutation(problem)

    def test_modular_beam_ranks_every_missing_left_fiber(self):
        problem = ExistentialModularMultiplicationProblem(
            5, 1, (1, 1, 2), (1, 1, 2)
        )
        coefficient_count = problem.n * (problem.n + 1) // 2 + 1
        ranked = rank_missing_lefts(
            problem, {1}, (0.0,) * coefficient_count, 0
        )
        self.assertEqual(ranked, [(0.0, 2), (0.0, 3), (0.0, 4)])

    def test_modular_square_beam_ranks_every_missing_input_fiber(self):
        problem = ExistentialModularSquareProblem(
            5, (1, 1, 2), (1, 1, 2)
        )
        coefficient_count = problem.n * (problem.n + 1) // 2 + 1
        ranked = rank_missing_inputs(
            problem, {0, 1}, (0.0,) * coefficient_count, 0
        )
        self.assertEqual(ranked, [(0.0, 2), (0.0, 3), (0.0, 4)])

    def test_nonunit_left_is_covered_only_when_all_rights_close(self):
        problem = ExistentialModularMultiplicationProblem(
            9, 3, (1, 1, 2, 4), (1, 1, 2, 4)
        )
        left_three = {
            semantic for semantic in problem.semantic_groups()
            if semantic[0] == 3
        }
        self.assertEqual(len(left_three), 3)
        one_semantic = {next(iter(left_three))}
        self.assertNotIn(3, fully_covered_lefts(problem, one_semantic))
        self.assertIn(3, fully_covered_lefts(problem, left_three))

    @unittest.skipUnless(
        importlib.util.find_spec("pysat"), "python-sat is not installed"
    )
    def test_operand_swap_coefficient_orbits_close_swapped_fiber(self):
        problem = ExistentialRadixMultiplicationProblem(
            1, 1, (1,), (1,), (1,)
        )
        solver = CodebookCegar(
            problem,
            active_semantics=((0, 1, 0),),
            coordinate_symmetry_permutations=((1, 0, 2),),
        )
        master = IncrementalSatCodebookMaster(solver)
        selected = master.solve()
        self.assertIsNotNone(selected)
        primal = solver.primal(selected)
        self.assertEqual(primal.status, 0)
        verified, message, closure = solver.verify_active_qubo(primal.x)
        self.assertTrue(verified, message)
        self.assertIn((1, 0, 0), closure)

        expanded = solver.expand_coefficients(primal.x)
        for row, lifted in enumerate(solver.lifted):
            original, auxiliary = lifted
            self.assertAlmostEqual(
                float(solver.feature_matrix[row] @ primal.x),
                sum(
                    coefficient * feature
                    for coefficient, feature in zip(
                        expanded, _features(original, auxiliary)
                    )
                ),
            )
        master.delete()

    @unittest.skipUnless(
        importlib.util.find_spec("pysat"), "python-sat is not installed"
    )
    def test_partial_radix_product_core_can_close_extra_fibers(self):
        problem = ExistentialRadixMultiplicationProblem(
            2, 2, (1, 1), (1, 1), (1, 1, 2)
        )
        active = ((0, 0, 0), (0, 1, 0), (1, 0, 0), (1, 1, 1))
        codebook = CodebookCegar(problem, active_semantics=active)
        master = IncrementalSatCodebookMaster(codebook)
        selected = master.solve()
        self.assertIsNotNone(selected)
        primal = codebook.primal(selected)
        self.assertEqual(primal.status, 0)
        verified, message, closure = codebook.verify_active_qubo(primal.x)
        self.assertTrue(verified, message)
        self.assertTrue(set(active).issubset(closure))
        self.assertGreaterEqual(len(closure), len(active))
        master.delete()

    @unittest.skipUnless(
        importlib.util.find_spec("pysat"), "python-sat is not installed"
    )
    def test_partial_square_core_reports_automatic_zero_closure(self):
        problem = ExistentialModularSquareProblem(
            5, (1, 2, 2), (1, 1, 3)
        )
        active = ((0, 0), (1, 1), (2, 4))
        codebook = CodebookCegar(
            problem, auxiliary_bits=1, active_semantics=active
        )
        self.assertEqual(
            [semantic for semantic, _rows in codebook.groups], list(active)
        )
        self.assertFalse(codebook.complete_semantics)

        master = IncrementalSatCodebookMaster(codebook)
        selected = master.solve()
        self.assertIsNotNone(selected)
        primal = codebook.primal(selected)
        self.assertEqual(primal.status, 0)
        verified, message, closure = codebook.verify_active_qubo(primal.x)
        self.assertTrue(verified, message)
        self.assertTrue(set(active).issubset(closure))
        master.delete()

    @unittest.skipUnless(
        importlib.util.find_spec("pysat"), "python-sat is not installed"
    )
    def test_incremental_sat_square_factoring_obeys_structure_budgets(self):
        problem = ExistentialModularSquareProblem(
            5, (1, 2, 2), (1, 1, 3)
        )
        codebook = CodebookCegar(problem)
        master = IncrementalSatCodebookMaster(codebook)
        master.add_square_output_factoring(3, 0)
        master.add_square_input_gray_factoring(3, 3)
        selected = master.solve()
        self.assertIsNotNone(selected)

        rows = [
            codebook.lifted[row][0] for row in selected
        ]
        outputs_by_residue = {}
        inputs_by_residue = {}
        for (semantic, _group_rows), row in zip(codebook.groups, rows):
            inputs_by_residue[semantic[0]] = row[:3]
            outputs_by_residue.setdefault(semantic[1], set()).add(row[3:])
        self.assertTrue(all(
            len(outputs) == 1 for outputs in outputs_by_residue.values()
        ))
        non_gray = sum(
            sum(
                left != right
                for left, right in zip(
                    inputs_by_residue[value],
                    inputs_by_residue[(value + 1) % problem.modulus],
                )
            ) != 1
            for value in range(problem.modulus)
        )
        self.assertLessEqual(non_gray, 3)

        master.add_nogood(selected)
        self.assertNotEqual(selected, master.solve())
        master.delete()

    @unittest.skipUnless(
        importlib.util.find_spec("pysat"), "python-sat is not installed"
    )
    def test_weighted_radix_carry_factoring_obeys_exact_budget(self):
        problem = ExistentialModularSquareProblem(
            5, (1, 2, 2), (1, 1, 3)
        )
        codebook = CodebookCegar(problem)
        master = IncrementalSatCodebookMaster(codebook)
        minimum = master.add_square_input_carry_factoring(3, 6)
        self.assertEqual(minimum, 6)
        selected = master.solve()
        self.assertIsNotNone(selected)
        rows = [codebook.lifted[row][0] for row in selected]
        inputs = {
            semantic[0]: row[:3]
            for (semantic, _group_rows), row in zip(codebook.groups, rows)
        }
        cost = sum(
            RadixCarryGraph.edge_cost(inputs[value], inputs[value + 1])
            for value in range(problem.modulus - 1)
        )
        self.assertLessEqual(cost, 6)
        master.delete()

    def test_known_square_radices_have_small_carry_walks(self):
        expected = {
            23: ((1, 1, 1, 2, 6, 11), 38),
            25: ((1, 1, 2, 5, 5, 10), 42),
            27: ((1, 1, 3, 3, 9, 9), 46),
            32: ((1, 1, 1, 4, 8, 16), 56),
        }
        for modulus, (basis, cost) in expected.items():
            with self.subTest(modulus=modulus):
                graph = RadixCarryGraph.build(modulus, basis)
                self.assertEqual(graph.shortest_walk()[0], cost)

    def test_factored_affine_exposure_checkpoints_are_exact(self):
        directory = (
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
        )
        expected = {
            29: ("unsat", 4),
            31: ("unsat", 2),
            37: ("unknown", 10),
            43: ("unsat", 0),
            53: ("unsat", 0),
            61: ("unsat", 0),
            67: ("unknown", 20),
        }
        for modulus, (status, certificate_count) in expected.items():
            with self.subTest(modulus=modulus):
                data = json.loads((
                    directory / f"n{modulus}-factored-affine-exposure.json"
                ).read_text(encoding="utf-8"))
                self.assertEqual(data["status"], status)
                self.assertEqual(len(data["certificates"]), certificate_count)
                problem = ExistentialModularMultiplicationProblem(
                    modulus,
                    1,
                    tuple(data["left_basis"]),
                    tuple(data["right_basis"]),
                )
                feature_count = len(_features((0,) * problem.n, ()))
                for certificate in data["certificates"]:
                    moments = [Fraction(0) for _ in range(feature_count)]
                    contradiction = Fraction(0)
                    for kind in ("lower_rows", "zero_rows"):
                        for row in certificate[kind]:
                            weight = Fraction(*row["weight"])
                            if kind == "lower_rows":
                                self.assertGreaterEqual(weight, 0)
                                if not problem.is_valid(row["original"]):
                                    contradiction += weight
                            else:
                                self.assertTrue(
                                    problem.is_valid(row["original"])
                                )
                            for column, value in enumerate(_features(
                                row["original"], row["auxiliary"]
                            )):
                                moments[column] += weight * value
                    self.assertFalse(any(moments))
                    self.assertEqual(
                        contradiction,
                        Fraction(*certificate["contradiction"]),
                    )
                    self.assertGreater(contradiction, 0)

    def test_finite_domain_master_obeys_nogoods(self):
        problem = ExistentialModularMultiplicationProblem(
            5, 1, (1, 1, 2), (1, 1, 2)
        )
        solver = CodebookCegar(problem, seed=7)
        first = solver.solve_master_csp()
        self.assertIsNotNone(first)
        self.assertEqual(len(first), len(solver.rows_by_group))
        self.assertTrue(all(
            row in solver.rows_by_group[group]
            for group, row in enumerate(first)
        ))

        # Exclude that complete selection and require a distinct codebook.
        solver.clauses.append(tuple(
            row for group, row in enumerate(first)
            if len(solver.rows_by_group[group]) > 1
        ))
        second = solver.solve_master_csp(iteration=1)
        self.assertIsNotNone(second)
        self.assertNotEqual(first, second)

        solver.clauses.append(())
        self.assertIsNone(solver.solve_master_csp())

    def test_structured_prime_43_affine_family_has_forced_trade(self):
        codebook = find_scaled_affine_inverse_codebook(43)
        solver = CodebookCegar(
            codebook.lifted_problem(),
            candidate_groups=codebook.lifted_candidate_groups(),
        )
        self.assertEqual(len(solver.valid_rows), 108)
        self.assertEqual(solver.add_all_disjoint_two_cycle_clauses(), 217)
        self.assertIn((), solver.clauses)
        self.assertIsNone(solver.solve_master(0, 1.0))
        self.assertIsNone(solver.solve_master_csp())

        lifted = CodebookCegar(
            codebook.lifted_problem(),
            auxiliary_bits=1,
            candidate_groups=codebook.lifted_candidate_groups(),
        )
        with self.assertRaisesRegex(ValueError, "zero auxiliaries"):
            lifted.add_all_disjoint_two_cycle_clauses()

    def assert_clause_is_sound(self, solver, clause):
        forced = tuple(
            rows[0] for rows in solver.rows_by_group if len(rows) == 1
        )
        self.assertEqual(solver.primal((*forced, *clause)).status, 2)

    def test_explicit_global_row_primal_matches_full_system(self):
        problem = ExistentialModularMultiplicationProblem(
            7, 1, (1, 2, 3), (1, 2, 3)
        )
        solver = CodebookCegar(problem)
        solver.add_all_disjoint_two_cycle_clauses()
        clause = solver.clauses[0]
        forced = tuple(
            rows[0] for rows in solver.rows_by_group if len(rows) == 1
        )
        selected = (*forced, *clause)
        self.assertEqual(solver.primal(selected).status, 2)
        self.assertEqual(
            solver.primal_on_global_rows(
                selected, range(solver.feature_matrix.shape[0])
            ).status,
            2,
        )

    def test_bulk_pair_cycle_clauses_are_sound_nogoods(self):
        problem = ExistentialModularMultiplicationProblem(
            7, 1, (1, 2, 3), (1, 2, 3)
        )
        solver = CodebookCegar(problem)

        self.assertEqual(solver.add_all_disjoint_two_cycle_clauses(), 2)
        self.assertEqual(len(solver.clauses), 2)
        for clause in solver.clauses:
            self.assert_clause_is_sound(solver, clause)

    def test_bulk_subcube_clauses_are_sound_nogoods(self):
        problem = ExistentialModularMultiplicationProblem(
            7, 1, (1, 1, 2, 3), (1, 1, 2, 3)
        )
        solver = CodebookCegar(problem)

        pair_count = solver.add_all_disjoint_two_cycle_clauses()
        subcube_count = solver.add_all_disjoint_subcube_clauses()
        self.assertEqual((pair_count, subcube_count), (64, 8))
        self.assertEqual(len(solver.clauses), 72)
        for clause in solver.clauses:
            self.assert_clause_is_sound(solver, clause)

    def test_checked_in_canonical_policy_farkas_certificates(self):
        path = (
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
            / "n43-k1-width7-canonical-policy-farkas-exact.json"
        )
        data = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(data["certificate_count"], 4)
        for certificate in data["certificates"]:
            problem = ExistentialModularMultiplicationProblem(
                data["modulus"],
                data["target"],
                tuple(certificate["left_basis"]),
                tuple(certificate["right_basis"]),
            )
            feature_count = len(_features((0,) * problem.n, ()))
            moments = [Fraction(0) for _ in range(feature_count)]
            contradiction = Fraction(0)
            for kind in ("lower_rows", "zero_rows"):
                for row in certificate[kind]:
                    weight = Fraction(*row["weight"])
                    for column, value in enumerate(
                        _features(row["original"], row["auxiliary"])
                    ):
                        moments[column] += weight * value
                    if kind == "lower_rows" and not problem.is_valid(
                        row["original"]
                    ):
                        contradiction += weight
            self.assertFalse(any(moments))
            self.assertEqual(
                contradiction, Fraction(*certificate["contradiction"])
            )
            self.assertGreater(contradiction, 0)


if __name__ == "__main__":
    unittest.main()

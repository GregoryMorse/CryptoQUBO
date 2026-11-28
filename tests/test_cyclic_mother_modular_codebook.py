import unittest
import json
from pathlib import Path

from scripts.search_cyclic_mother_modular_codebook import (
    antipodal_literal,
    decode_solution,
    find_tied_representation,
    find_offset_representation,
    find_multi_mother_representation,
    least_primitive_root,
    representation_system,
    semantic_codebook,
    verify_representation,
)
from sat_qubo.modular_qubo import (
    ExistentialModularMultiplicationProblem,
    qubo_energy,
    verify_existential_modular_multiplication_qubo,
)
from scipy.optimize import Bounds, LinearConstraint, milp
import numpy as np
from scripts.solve_structured_cyclic_mother_joint_milp import (
    decode_operand_words,
    operand_representation_system,
)


class CyclicMotherCodebookTests(unittest.TestCase):
    def test_antipodal_literal(self):
        self.assertEqual((0, 3, 1), antipodal_literal(0, 3, 5))
        self.assertEqual((1, 3, -1), antipodal_literal(0, 8, 5))
        self.assertEqual((0, 8, 1), antipodal_literal(1, 3, 5))

    def test_p5_strict_mother_representation(self):
        # g=2 has exponent-order residues 1,2,4,3.  The two coordinate
        # sequences are shifts by one and are antipodal at half-period two.
        prime = 5
        basis = (1, 1, 1, 2)
        generator = least_primitive_root(prime)
        matrix, rhs = representation_system(
            prime, basis, generator, cutoff=3, delta=1
        )
        # Independent half-period sequences for the first three coordinates,
        # followed by the (one-coordinate) mother sequence.
        solution = (1, 0, 0, 0, 0, 0, 0, 1)
        self.assertEqual(tuple(matrix @ solution), tuple(rhs))
        codewords = decode_solution(
            solution, prime, basis, cutoff=3, delta=1
        )
        verify_representation(codewords, prime, basis, generator)
        self.assertEqual(
            ((1, 0, 0, 0), (0, 0, 0, 1),
             (0, 1, 1, 1), (1, 1, 1, 0)),
            codewords,
        )

        problem = ExistentialModularMultiplicationProblem(
            prime, 1, basis, basis
        )
        codebook = semantic_codebook(codewords, prime, generator)
        self.assertEqual(set(problem.semantic_groups()), set(codebook))
        for semantic, row in codebook.items():
            self.assertEqual(semantic, problem.residues(row))

    def test_arbitrary_tied_pair_recovers_p5_example(self):
        status, codewords, _message = find_tied_representation(
            5, (1, 1, 1, 2), 2, (0, 1), 0
        )
        self.assertEqual("feasible", status)
        verify_representation(codewords, 5, (1, 1, 1, 2), 2)

        offset_status, offset_words, _message = find_offset_representation(
            5, (1, 1, 1, 2), 2, (0, 1), (0, 0)
        )
        self.assertEqual("feasible", offset_status)
        verify_representation(offset_words, 5, (1, 1, 1, 2), 2)

        multi_status, multi_words, _message = find_multi_mother_representation(
            5, (1, 1, 1, 2), 2,
            ((0, 1), (2,)), ((0, 0), (0,)),
        )
        self.assertEqual("feasible", multi_status)
        verify_representation(multi_words, 5, (1, 1, 1, 2), 2)

    def test_shared_mother_has_independent_operand_free_sequences(self):
        matrix, rhs = operand_representation_system(
            5, (1, 1, 1, 2), 2, (0, 1), (0, 0), "shared_mother"
        )
        self.assertEqual((8, 10), matrix.shape)
        result = milp(
            np.zeros(10),
            integrality=np.ones(10, dtype=np.uint8),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(matrix, rhs, rhs),
        )
        self.assertEqual(0, result.status)
        assignment = tuple(int(round(value)) for value in result.x)
        left, right = decode_operand_words(
            assignment,
            prime=5,
            basis=(1, 1, 1, 2),
            tied_coordinates=(0, 1),
            offsets=(0, 0),
            operand_mode="shared_mother",
        )
        verify_representation(left, 5, (1, 1, 1, 2), 2)
        verify_representation(right, 5, (1, 1, 1, 2), 2)

        left_matrix, left_rhs = operand_representation_system(
            5, (1, 1, 1, 2), 2, (0, 1), (0, 0), "left_mother_only"
        )
        self.assertEqual((8, 14), left_matrix.shape)
        left_result = milp(
            np.zeros(14),
            integrality=np.ones(14, dtype=np.uint8),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(left_matrix, left_rhs, left_rhs),
        )
        self.assertEqual(0, left_result.status)

    def test_p37_joint_positive_control_artifacts(self):
        root = Path(__file__).resolve().parents[1]
        artifact_dir = root / "research_results" / "fixed_modular_qubo"
        for name in (
            "structured_cyclic_mother_joint_left_p37_20260803.json",
            "structured_cyclic_mother_joint_bridge_p37_20260803.json",
        ):
            payload = json.loads((artifact_dir / name).read_text())
            self.assertEqual("sat", payload["status"])
            self.assertTrue(payload["exact_integer_verified"])
            self.assertTrue(payload["designed_zero_rows_verified"])
            problem = ExistentialModularMultiplicationProblem(
                payload["prime"], 1,
                tuple(payload["basis"]), tuple(payload["basis"]),
            )
            coefficients = tuple(payload["coefficients"])
            self.assertTrue(
                verify_existential_modular_multiplication_qubo(
                    problem, coefficients, 0
                )[0]
            )
            left = payload["left_codewords_by_exponent"]
            right = payload["right_codewords_by_exponent"]
            period = payload["prime"] - 1
            self.assertTrue(all(
                qubo_energy(
                    coefficients,
                    tuple(left[phase]) + tuple(right[-phase % period]),
                ) == 0
                for phase in range(period)
            ))


if __name__ == "__main__":
    unittest.main()

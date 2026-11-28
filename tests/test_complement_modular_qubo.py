import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from sat_qubo.modular_qubo import (
    qubo_energy,
    verify_existential_modular_multiplication_qubo,
)
from scripts.search_complement_modular_qubo import (
  ComplementInvariantCegar,
  IncrementalSatComplementMaster,
  _spin_couplings_to_boolean_qubo,
)
from scripts.exactify_fixed_modular_candidate import qubo_energies
from scripts.rank_complement_radices import (
    complement_domain_score,
    geometric_complement_domain_score,
    rank_symmetric_complement_radices,
    representation_counts,
)
from scripts.rank_quadratic_radices import (
    quadratic_fiber_score,
    rank_quadratic_radices,
)
from scripts.run_remote_compact_modular_campaign import n81_geometry_jobs


class ComplementModularQuboTests(unittest.TestCase):
    def assert_certificate(self, filename):
        path = (
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
            / filename
        )
        data = json.loads(path.read_text(encoding="utf-8"))
        solver = ComplementInvariantCegar(
            data["modulus"], data["left_basis"], data["right_basis"]
        )
        selected = tuple(data["selected_options"])
        self.assertEqual(len(selected), (data["modulus"] - 1) // 2)
        self.assertTrue(all(
            option in solver.domains[group]
            for group, option in enumerate(selected)
        ))
        verified, message, witnesses = (
            verify_existential_modular_multiplication_qubo(
                solver.problem, data["coefficients"], 0
            )
        )
        self.assertTrue(verified, message)
        self.assertEqual(len(witnesses), data["modulus"] - 1)

        # The stored QUBO is invariant under simultaneous complement, the
        # exact symmetry used to quotient the joint witness search.
        for row in solver.rows:
            complement = tuple(1 - bit for bit in row)
            self.assertEqual(
                qubo_energy(data["coefficients"], row, ()),
                qubo_energy(data["coefficients"], complement, ()),
            )

    def test_new_prime_43_expanded_radix_certificate(self):
        self.assert_certificate("n43-k1-width7-complement-normalized.json")

    def test_new_prime_47_expanded_radix_certificate(self):
        self.assert_certificate(
            "n47-k1-width7-complement-alternating.json"
        )

    def test_new_prime_53_expanded_radix_certificate(self):
        self.assert_certificate(
            "n53-k1-width8-complement-alternating-e.json"
        )

    def test_spin_feature_complement_quotient_is_exact(self):
        solver = ComplementInvariantCegar(
            23, (1, 1, 3, 6, 12), (1, 1, 3, 6, 12)
        )
        half = len(solver.rows) // 2
        for row in range(half):
            complement = len(solver.rows) - 1 - row
            self.assertEqual(
                solver.integer_features[row],
                solver.integer_features[complement],
            )
            self.assertEqual(
                solver.margin[row], solver.margin[complement]
            )

    def test_spin_couplings_convert_to_standard_boolean_qubo(self):
        couplings = (0.25, -0.5, 0.75)
        coefficients = _spin_couplings_to_boolean_qubo(couplings, 3)
        for word in range(8):
            bits = tuple((word >> bit) & 1 for bit in range(3))
            spins = tuple(2 * bit - 1 for bit in bits)
            expected = 1 + sum((
                couplings[0] * spins[0] * spins[1],
                couplings[1] * spins[0] * spins[2],
                couplings[2] * spins[1] * spins[2],
            ))
            self.assertAlmostEqual(
                qubo_energy(coefficients, bits, ()), expected
            )

    def test_vectorized_qubo_energies_match_scalar_ordering(self):
        rows = np.asarray([
            [(word >> bit) & 1 for bit in range(3)]
            for word in range(8)
        ])
        coefficients = (2, -3, 5, 7, -11, 13, -17)
        self.assertEqual(
            qubo_energies(rows, coefficients).tolist(),
            [
                qubo_energy(coefficients, tuple(row), ())
                for row in rows
            ],
        )

    def test_alternating_lp_reports_the_found_codebook(self):
        solver = ComplementInvariantCegar(5, (1, 1, 3), (1, 1, 3))
        selected, _couplings, margin, diagnostic = (
            solver.alternating_soft_zero_lp(
                restarts=2,
                steps=10,
                seed=0,
                separation_batch=4,
            )
        )
        self.assertIsNotNone(selected)
        self.assertGreater(margin, 0)
        self.assertEqual(tuple(diagnostic["selected_options"]), selected)
        self.assertEqual(diagnostic["normalized_margin"], margin)
        self.assertFalse(diagnostic["timed_out"])

    def test_alternating_lp_supports_compact_dense_feature_storage(self):
        solver = ComplementInvariantCegar(
            5,
            (1, 1, 3),
            (1, 1, 3),
            quotient_features=True,
            dense_features=True,
        )
        self.assertIsInstance(solver.features, np.ndarray)
        self.assertEqual(solver.features.dtype, np.int8)
        selected, _couplings, margin, _diagnostic = (
            solver.alternating_soft_zero_lp(
                restarts=2,
                steps=10,
                seed=0,
                separation_batch=4,
            )
        )
        self.assertIsNotNone(selected)
        self.assertGreater(margin, 0)

    def test_complement_radix_domain_ranking(self):
        counts = representation_counts(5, (1, 1, 3))
        self.assertEqual(sum(counts), 8)
        self.assertEqual(
            complement_domain_score(5, counts, counts), (1, 5, -4)
        )
        ranked = rank_symmetric_complement_radices(5, 3)
        self.assertEqual(
            {basis for score, basis in ranked if score == (1, 5, -4)},
            {(1, 1, 3), (1, 2, 2)},
        )
        self.assertEqual(
            geometric_complement_domain_score(5, counts, counts)[1:],
            (1, 5, -4),
        )
        geometric = rank_symmetric_complement_radices(
            5, 3, ordering="geometric"
        )
        self.assertEqual(
            {basis for score, basis in geometric if score[1:] == (1, 5, -4)},
            {(1, 1, 3), (1, 2, 2)},
        )

    def test_complement_radix_may_sum_to_multiple_of_modulus(self):
        solver = ComplementInvariantCegar(
            5, (1, 1, 3, 5), (1, 1, 3, 5)
        )
        self.assertEqual(sum(solver.problem.left_basis), 10)

    def test_normalized_lp_filter_is_sound_on_small_sat_case(self):
        solver = ComplementInvariantCegar(5, (1, 1, 3), (1, 1, 3))
        passed, result = solver.normalized_joint_lp_filter(timeout=10)
        self.assertTrue(passed)
        self.assertIsNotNone(result.x)

    def test_incremental_complement_master_retains_nogoods(self):
        solver = ComplementInvariantCegar(5, (1, 1, 3), (1, 1, 3))
        master = IncrementalSatComplementMaster(solver)
        try:
            first = master.solve()
            self.assertIsNotNone(first)
            master.add_nogood(first)
            second = master.solve()
            self.assertIsNotNone(second)
            self.assertNotEqual(first, second)
            self.assertTrue(all(
                option in solver.domains[group]
                for group, option in enumerate(second)
            ))
        finally:
            master.delete()

    def test_nonunit_complement_ranking_uses_all_semantic_classes(self):
        counts = representation_counts(9, (1, 1, 3, 4))
        score = complement_domain_score(9, counts, counts, target=3)
        semantics = {
            min((left, right), ((-left) % 9, (-right) % 9))
            for left in range(9)
            for right in range(9)
            if left * right % 9 == 3
        }
        domains = [
            counts[left] * counts[right] for left, right in semantics
        ]
        self.assertEqual(score, (min(domains), sum(domains), -max(domains)))

    def test_quadratic_radix_ranking_measures_feature_variability(self):
        flexible = quadratic_fiber_score(9, (1, 2, 3, 3), target=3)
        rigid = quadratic_fiber_score(9, (1, 1, 3, 4), target=3)
        self.assertGreater(flexible, rigid)
        ranked = rank_quadratic_radices(
            9, 4, target=3, limit=4, prefilter_limit=4
        )
        self.assertEqual(ranked[0]["basis"], [1, 2, 3, 3])
        self.assertEqual(ranked[0]["bases_tested"], 4)

    def test_n81_geometry_wave_uses_unique_radix_pairs(self):
        bases = (
            (1, 1, 1, 1, 2, 5, 10, 20, 40),
            (1, 1, 1, 1, 2, 6, 11, 20, 38),
            (1, 1, 1, 1, 2, 6, 11, 21, 37),
            (1, 1, 1, 1, 2, 6, 11, 22, 36),
            (1, 1, 1, 1, 2, 5, 11, 20, 39),
            (1, 1, 1, 1, 3, 6, 11, 20, 37),
        )
        ranked = [{"basis": list(basis)} for basis in bases]
        with patch(
            "scripts.run_remote_compact_modular_campaign."
            "rank_quadratic_radices",
            return_value=ranked,
        ):
            jobs = n81_geometry_jobs()
        # Per target: four priority pairs x four initializations, followed
        # by six fresh geometry pairs.
        self.assertEqual(len(jobs), 44)
        self.assertEqual(len({name for name, _command, _path in jobs}), 44)


if __name__ == "__main__":
    unittest.main()

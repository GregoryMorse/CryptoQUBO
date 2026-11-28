import itertools
import unittest

from compiler.symmetric_qubo import (
    bounded_complete_weights,
    bounded_two_complete_weights,
    popcount_accept_set_qubo,
    popcount_accept_set_coefficient_two_qubo,
    popcount_interval_qubo,
    popcount_modular_qubo,
    symmetric_gate_qubo,
    symmetric_gate_coefficient_two_qubo,
    symmetric_gate_thermometer_qubo,
)


class SymmetricQuboTests(unittest.TestCase):
    def test_bounded_complete_radices(self):
        for total in range(21):
            for cap in range(1, 7):
                weights = bounded_complete_weights(total, cap)
                sums = {
                    sum(w * b for w, b in zip(weights, bits))
                    for bits in itertools.product((0, 1), repeat=len(weights))
                }
                self.assertEqual(sums, set(range(total + 1)))
                self.assertTrue(all(weight <= cap for weight in weights))

    def test_bounded_two_complete_radices(self):
        for total in range(21):
            for cap in range(1, 7):
                weights = bounded_two_complete_weights(total, cap)
                sums = sorted({
                    sum(w * b for w, b in zip(weights, bits))
                    for bits in itertools.product((0, 1), repeat=len(weights))
                })
                self.assertEqual(sums[0] if sums else 0, 0)
                self.assertEqual(sums[-1] if sums else 0, total)
                self.assertTrue(all(
                    right - left <= 2 for left, right in zip(sums, sums[1:])
                ))

    def test_every_interval_through_six_inputs(self):
        for n in range(1, 7):
            for lower in range(n + 1):
                for upper in range(lower, n + 1):
                    result = popcount_interval_qubo(n, lower, upper)
                    self.assertTrue(result.audit()["verified"])

    def test_range_coefficient_tradeoff(self):
        for n in range(2, 11):
            for lower in range(n):
                for upper in range(lower + 1, n + 1):
                    result = popcount_interval_qubo(
                        n, lower, upper, coefficient_cap=1
                    )
                    audit = result.audit()
                    self.assertLessEqual(audit["max_abs_coefficient"], 1)
                    self.assertLessEqual(
                        audit["auxiliary_count"], upper - lower - 1
                    )

    def test_exact_count_is_maxq2_without_auxiliaries(self):
        for n in range(1, 13):
            for target in range(n + 1):
                result = popcount_interval_qubo(
                    n, target, target, coefficient_cap=2
                )
                audit = result.audit()
                self.assertEqual(audit["auxiliary_count"], 0)
                self.assertLessEqual(audit["max_abs_coefficient"], 2)

    def test_parity_cap_eight(self):
        for n in range(2, 17):
            for residue in (0, 1):
                result = popcount_modular_qubo(
                    n, 2, residue, coefficient_cap=8
                )
                audit = result.audit()
                self.assertLessEqual(audit["max_abs_coefficient"], 8)
                self.assertTrue(audit["verified"])

    def test_modular_popcount_unary_bound(self):
        for modulus in range(2, 7):
            cap = 2 * modulus * modulus
            for n in range(modulus, 3 * modulus + 1):
                result = popcount_modular_qubo(
                    n, modulus, 0, coefficient_cap=cap
                )
                self.assertLessEqual(
                    result.audit()["max_abs_coefficient"], cap
                )

    def test_every_symmetric_accept_set_through_six_inputs(self):
        for n in range(1, 7):
            for mask in range(1 << (n + 1)):
                accepted = tuple(
                    weight for weight in range(n + 1)
                    if (mask >> weight) & 1
                )
                result = popcount_accept_set_qubo(n, accepted)
                audit = result.audit()
                self.assertTrue(audit["verified"])
                expected = 0 if len(accepted) in (0, n + 1) else len(accepted) - 1
                self.assertEqual(audit["auxiliary_count"], expected)

    def test_every_symmetric_gate_through_six_inputs(self):
        for n in range(1, 7):
            for mask in range(1 << (n + 1)):
                accepted = tuple(
                    weight for weight in range(n + 1)
                    if (mask >> weight) & 1
                )
                result = symmetric_gate_qubo(n, accepted)
                audit = result.audit()
                self.assertTrue(audit["verified"])
                self.assertEqual(audit["auxiliary_count"], n)
                self.assertLessEqual(audit["max_abs_coefficient"], 4)

    def test_thermometer_gate_bound_through_eight_inputs(self):
        for n in range(1, 9):
            # Alternating and irregular accept sets exercise both signs of
            # every finite difference without enumerating 2**9 functions.
            families = (
                tuple(weight for weight in range(n + 1) if weight & 1),
                tuple(weight for weight in range(n + 1) if weight % 3 != 1),
                tuple(weight for weight in range(n + 1) if (weight * weight + 1) % 5 < 2),
            )
            for accepted in families:
                result = symmetric_gate_thermometer_qubo(n, accepted)
                audit = result.audit()
                self.assertLessEqual(audit["max_abs_coefficient"], 4)
                self.assertEqual(audit["auxiliary_count"], n)

    def test_coefficient_two_gate_bound_through_eight_inputs(self):
        for n in range(1, 9):
            families = (
                tuple(weight for weight in range(n + 1) if weight & 1),
                tuple(weight for weight in range(n + 1) if weight % 3 != 1),
                tuple(weight for weight in range(n + 1) if (weight * weight + 1) % 5 < 2),
            )
            for accepted in families:
                result = symmetric_gate_coefficient_two_qubo(n, accepted)
                audit = result.audit()
                self.assertLessEqual(audit["max_abs_coefficient"], 2)
                self.assertEqual(audit["auxiliary_count"], 3 * n)

    def test_coefficient_two_arbitrary_constraint_through_eight_inputs(self):
        for n in range(1, 9):
            families = (
                tuple(weight for weight in range(n + 1) if weight & 1),
                tuple(weight for weight in range(n + 1) if weight % 3 != 1),
                tuple(weight for weight in range(n + 1) if (weight * weight + 1) % 5 < 2),
            )
            for accepted in families:
                result = popcount_accept_set_coefficient_two_qubo(n, accepted)
                audit = result.audit()
                self.assertLessEqual(audit["max_abs_coefficient"], 2)
                self.assertEqual(audit["auxiliary_count"], 3 * n + 1)


if __name__ == "__main__":
    unittest.main()

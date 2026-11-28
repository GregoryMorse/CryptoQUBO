import json
import math
from pathlib import Path
import random
import unittest

from sat_qubo.factoring_qubo import (
    _cached_square_crt_moduli,
    _compact_modular_auxiliary_count,
    check_bqm,
    get_covering_primes,
    get_crt_factoring_qubo,
    get_crt_factoring_qubo_sqr,
    get_crt_modulus_cost,
    get_floor_div_const_qubo,
    get_montgomery_factoring_qubo,
    get_multiplication_factoring_qubo,
    get_power_two_unit_log_factoring_qubo,
    get_qubo_metrics,
    load_num,
    mahler_lift_components,
    mahler_lift_trace,
    mahler_unit_power,
    num_to_num_limit_pow2,
    toom_cook_k,
    unit_log_coordinates,
)
from scripts.search_power_two_unit_log_qubo import _verify as verify_unit_log


class FactoringQuboTests(unittest.TestCase):
    def test_mahler_unit_power_and_parity_dependent_lift(self):
        for width in range(1, 11):
            modulus = 1 << width
            for exponent in range(modulus):
                direct = (
                    pow(5, exponent, 1 << (width + 2)) - 1
                ) // 4
                self.assertEqual(
                    mahler_unit_power(exponent, width),
                    direct % modulus,
                )
            if width == 10:
                continue
            for lower in range(modulus):
                carry, lucas, correction = mahler_lift_components(
                    lower, width
                )
                self.assertEqual(correction, carry ^ lucas)
                target_width = width + 1
                expected_lucas = (
                    math.comb(lower, (target_width + 1) // 2) % 2
                    if target_width % 2 else 0
                )
                self.assertEqual(lucas, expected_lucas)
                for high in (0, 1):
                    exponent = lower + (high << width)
                    lifted = mahler_unit_power(exponent, width + 1)
                    expected = (
                        mahler_unit_power(lower, width)
                        + ((high ^ correction) << width)
                    )
                    self.assertEqual(lifted, expected)
        for width in range(2, 13):
            for exponent in range(1 << width):
                trace = mahler_lift_trace(exponent, width)
                self.assertEqual(len(trace), width - 1)
                for old_width, components in enumerate(trace, 1):
                    self.assertEqual(
                        components,
                        mahler_lift_components(
                            exponent % (1 << old_width), old_width
                        ),
                    )

    def test_power_two_unit_log_round_trip(self):
        for exponent in range(2, 13):
            modulus = 1 << exponent
            for value in range(1, modulus, 2):
                sign, logarithm = unit_log_coordinates(value, exponent)
                recovered = pow(5, logarithm, modulus)
                if sign:
                    recovered = -recovered % modulus
                self.assertEqual(recovered, value)

    def test_power_two_unit_log_factoring_qubo_exhaustive_small(self):
        target = 35
        for branch in (0, 1):
            encoding = get_power_two_unit_log_factoring_qubo(
                target, 3, 3, sign_branch=branch
            )
            bqm, constant = encoding.to_bqm()
            target_sign = (target >> 1) & 1
            for left in range(4, 8):
                for right in range(4, 8):
                    if (
                        left % 2 == 0
                        or right % 2 == 0
                        or (left >> 1) & 1 != branch
                        or (right >> 1) & 1 != branch ^ target_sign
                    ):
                        continue
                    values = encoding.lifted_assignment(left, right)
                    factored_energy = encoding.energy(values)
                    expanded_energy = constant + sum(
                        values[first] * values[second] * coefficient
                        for (first, second), coefficient in bqm.items()
                    )
                    self.assertEqual(expanded_energy, factored_energy)
                    self.assertEqual(
                        factored_energy == 0, left * right == target
                    )

    def test_power_two_unit_log_factoring_qubo_128_and_256_bit_witnesses(self):
        cases = (
            (
                13835058055405620511,
                13835058056269818041,
                128,
            ),
            (
                255211775190703847598765523463949615391,
                255211775190703847607407498784813813241,
                256,
            ),
        )
        for left, right, target_bits in cases:
            with self.subTest(target_bits=target_bits):
                target = left * right
                self.assertEqual(target.bit_length(), target_bits)
                encoding = get_power_two_unit_log_factoring_qubo(
                    target,
                    left.bit_length(),
                    right.bit_length(),
                    sign_branch=(left >> 1) & 1,
                )
                witness = encoding.witness(left, right)
                self.assertEqual(encoding.energy(witness), 0)
                self.assertEqual(
                    encoding.metrics()["input_variables"],
                    left.bit_length() + right.bit_length(),
                )

    def test_compact_power_two_unit_log_r7_and_r8_certificates(self):
        root = Path(__file__).resolve().parents[1]
        for exponent, auxiliaries, witnesses in ((7, 3, 32), (8, 4, 64)):
            path = (
                root
                / "research_results"
                / f"power_two_unit_log_qubo_r{exponent}.json"
            )
            attempt = json.loads(
                path.read_text(encoding="utf-8")
            )["attempts"][0]
            verified, actual_witnesses, message = verify_unit_log(
                attempt["exponent"],
                attempt["auxiliary_variables"],
                tuple(attempt["coefficients"]),
            )
            self.assertTrue(verified, message)
            self.assertEqual(attempt["auxiliary_variables"], auxiliaries)
            self.assertEqual(len(actual_witnesses), witnesses)

    def test_square_crt_moduli_are_derived_as_coprime_prime_powers(self):
        moduli = _cached_square_crt_moduli()
        self.assertEqual(moduli, (7, 11, 13, 17, 19, 23, 25, 27, 32))
        for index, modulus in enumerate(moduli):
            self.assertTrue(all(
                math.gcd(modulus, other) == 1
                for other in moduli[index + 1:]
            ))

    def test_partial_modular_cache_classes_are_not_treated_as_complete(self):
        self.assertEqual(_compact_modular_auxiliary_count(81, 1), 0)
        self.assertEqual(_compact_modular_auxiliary_count(81, 3), 0)
        self.assertEqual(_compact_modular_auxiliary_count(81, 9), 0)
        self.assertEqual(_compact_modular_auxiliary_count(81, 27), 0)
        self.assertEqual(_compact_modular_auxiliary_count(128, 1), 0)
        self.assertIsNone(_compact_modular_auxiliary_count(128, 2))
        self.assertEqual(_compact_modular_auxiliary_count(128, 64), 0)

    def test_modulus81_nonzero_target_classes_are_now_complete_without_auxiliaries(self):
        # Unit scaling preserves the quadratic formula; gcd classes are
        # exactly 1, 3, 9 and 27 for the eighty nonzero targets modulo 81.
        for target in range(1, 81):
            self.assertEqual(_compact_modular_auxiliary_count(81, target), 0)

    def test_covering_moduli_cover_small_and_large_ranges(self):
        for bound, target in ((1, 1), (2, 1), (512, 77), (1 << 40, 81)):
            moduli = get_covering_primes(bound, target=target)
            self.assertGreaterEqual(math.lcm(*moduli) if moduli else 1, bound)

    def test_crt_covering_cost_counts_the_complete_modulus_block(self):
        # The cached relation for 43 itself needs no auxiliary, but reducing
        # two eight-bit operands into that radix certainly does.
        self.assertEqual(_compact_modular_auxiliary_count(43, 1), 0)
        complete = get_crt_modulus_cost(8, 8, 43, 1)
        self.assertGreater(complete["auxiliary_variables"], 0)

        bound = ((1 << 8) - 1) ** 2 + 1
        selected = get_covering_primes(
            bound, target=251 * 241, factor_bits=(8, 8)
        )
        self.assertGreaterEqual(math.lcm(*selected), bound)
        selected_cost = sum(
            get_crt_modulus_cost(8, 8, modulus, 251 * 241 % modulus)[
                "auxiliary_variables"
            ]
            for modulus in selected
        )
        legacy_cost = sum(
            get_crt_modulus_cost(8, 8, modulus, 251 * 241 % modulus)[
                "auxiliary_variables"
            ]
            for modulus in (53, 81, 128)
        )
        self.assertLess(selected_cost, legacy_cost)

    def test_power_two_mobius_block_beats_similar_prime_fallback(self):
        mobius = get_crt_modulus_cost(64, 64, 1024, 1)
        fallback = get_crt_modulus_cost(64, 64, 1021, 1)
        self.assertLess(
            mobius["auxiliary_variables"],
            fallback["auxiliary_variables"],
        )
        self.assertLess(
            mobius["max_abs_coefficient"],
            fallback["max_abs_coefficient"],
        )

    def test_exact_generic_toom_cook(self):
        rng = random.Random(0xC00C)
        for k in range(2, 8):
            for _ in range(10):
                left = rng.getrandbits(79)
                right = rng.getrandbits(83)
                self.assertEqual(toom_cook_k(left, right, k), left * right)
        self.assertEqual(toom_cook_k(0, 123, 4), 0)
        self.assertEqual(toom_cook_k(1, 123, 4), 123)

    def test_floor_division_by_constant_exhaustive(self):
        (
            dividend,
            dividend_coeffs,
            quotient,
            remainder,
            _,
            _,
            _,
            _,
            bqm,
            const,
            submap,
            _,
        ) = get_floor_div_const_qubo(31, 3)
        for value in range(32):
            check_bqm(
                load_num(
                    dividend,
                    num_to_num_limit_pow2(value, dividend_coeffs),
                ),
                bqm,
                const,
                submap,
            )
        self.assertTrue(quotient)
        self.assertTrue(remainder)

    def test_exact_division_by_constant_rejects_remainders(self):
        (
            dividend,
            dividend_coeffs,
            _,
            remainder,
            _,
            _,
            _,
            _,
            bqm,
            const,
            submap,
            _,
        ) = get_floor_div_const_qubo(31, 3, exact=True)
        self.assertEqual(remainder, [])
        for value in range(32):
            check_bqm(
                load_num(
                    dividend,
                    num_to_num_limit_pow2(value, dividend_coeffs),
                ),
                bqm,
                const,
                submap,
                iseq=value % 3 == 0,
            )

    def _assert_fixed_product_truth_table(
        self, method, pbits, qbits, target, basecase=18
    ):
        pvars, qvars, bqm, const, submap, _ = (
            get_multiplication_factoring_qubo(
                target, pbits, qbits, method=method, basecase=basecase
            )
        )
        for left in range(1 << pbits):
            for right in range(1 << qbits):
                check_bqm(
                    {
                        **load_num(pvars, left),
                        **load_num(qvars, right),
                    },
                    bqm,
                    const,
                    submap,
                    iseq=left * right == target,
                )
        metrics = get_qubo_metrics(bqm, pvars + qvars)
        self.assertEqual(
            metrics["terms"],
            metrics["linear_terms"] + metrics["quadratic_terms"],
        )
        self.assertGreater(metrics["max_abs_coefficient"], 0)

    def test_gradeschool_fixed_product_exhaustive(self):
        self._assert_fixed_product_truth_table("gradeschool", 3, 4, 35)

    def test_karatsuba_fixed_product_exhaustive(self):
        self._assert_fixed_product_truth_table(
            "karatsuba", 6, 6, 77, basecase=3
        )

    def test_toom_fixed_product_exhaustive(self):
        for method in ("toom2", "toom3", "toom3_gmp", "toom4"):
            with self.subTest(method=method):
                self._assert_fixed_product_truth_table(
                    method, 4, 4, 35, basecase=3
                )

    def test_crt_builder_uses_a_valid_factor_witness(self):
        pvars, qvars, _, bqm, const, submap, _ = get_crt_factoring_qubo(3, 5)
        check_bqm(
            {**load_num(pvars, 3), **load_num(qvars, 5)},
            bqm,
            const,
            submap,
        )

    def test_factor_ported_crt_builder_preserves_the_factor_witness(self):
        pvars, qvars, _, bqm, const, submap, _ = get_crt_factoring_qubo(
            251, 241, factor_ports=True
        )
        self.assertTrue(any(
            isinstance(variable, str) and variable.startswith("fp_")
            for pair in bqm for variable in pair
        ))
        check_bqm(
            {**load_num(pvars, 251), **load_num(qvars, 241)},
            bqm,
            const,
            submap,
        )

    def test_crt_square_builder_exhaustive(self):
        modulus = 17 * 19
        pvars, qvars, pcoeffs, qcoeffs, bqm, const, submap, _ = (
            get_crt_factoring_qubo_sqr(17, 19, mulsquare=True)
        )
        for left in range(17):
            for right in range(19):
                check_bqm(
                    {
                        **load_num(
                            pvars,
                            num_to_num_limit_pow2(left, pcoeffs),
                        ),
                        **load_num(
                            qvars,
                            num_to_num_limit_pow2(right, qcoeffs),
                        ),
                    },
                    bqm,
                    const,
                    submap,
                    iseq=(
                        left != right
                        and left * left % modulus == right * right % modulus
                    ),
                )

    def test_crt_square_catalog_builder_exhaustive(self):
        modulus = 17 * 19
        pvars, qvars, pcoeffs, qcoeffs, bqm, const, submap, _ = (
            get_crt_factoring_qubo_sqr(17, 19, mulsquare=False)
        )
        for left in range(17):
            for right in range(19):
                check_bqm(
                    {
                        **load_num(
                            pvars,
                            num_to_num_limit_pow2(left, pcoeffs),
                        ),
                        **load_num(
                            qvars,
                            num_to_num_limit_pow2(right, qcoeffs),
                        ),
                    },
                    bqm,
                    const,
                    submap,
                    iseq=(
                        left != right
                        and left * left % modulus == right * right % modulus
                    ),
                )

    def test_difference_of_squares_builder_exhaustive(self):
        pvars, qvars, _, bqm, const, submap, _ = (
            get_montgomery_factoring_qubo(17, 19, uniquediff=True)
        )
        for left in range(32):
            for right in range(16):
                if (left ^ right) & 1 == 0:
                    continue
                check_bqm(
                    {
                        **load_num(pvars, left),
                        **load_num(qvars, right),
                    },
                    bqm,
                    const,
                    submap,
                    iseq=left * left - right * right == 17 * 19,
                )

    def test_montgomery_builder_known_witness(self):
        pvars, qvars, _, bqm, const, submap, _ = (
            get_montgomery_factoring_qubo(17, 19)
        )
        check_bqm(
            {
                **load_num(pvars, (17 + 19) // 2),
                **load_num(qvars, (19 - 17) // 2),
            },
            bqm,
            const,
            submap,
        )


if __name__ == "__main__":
    unittest.main()

import itertools
import importlib.util
import json
from fractions import Fraction
from pathlib import Path
import unittest

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
    AffineInverseCodebook,
    ExistentialModularMultiplicationProblem,
    ExistentialModularSquareProblem,
    _boolean_qubo_to_normalized_spin_couplings,
    _spin_qubo_to_boolean_coefficients,
    analyze_prime_radix_lift,
    canonical_modular_target,
    canonical_unit_scaled_basis,
    covering_residue_bases,
    covering_residue_basis_orbits,
    direct_codebook_modular_multiplication_qubo,
    direct_linear_congruence_qubo,
    direct_one_hot_modular_multiplication_qubo,
    direct_prime_exponent_modular_multiplication_qubo,
    direct_prime_power_top_gcd_product_qubo,
    direct_power_of_two_exponent_product_qubo,
    direct_power_of_two_affine_unit_product_qubo,
    direct_power_of_two_affine_unit_product_qubo_q2,
    direct_power_of_two_unit_product_qubo,
    direct_power_of_two_unit_product_qubo_q2,
    direct_power_of_two_unit_product_qubo_q2_sparse,
    direct_power_of_two_unit_product_qubo_q2_chart,
    direct_prime_zero_product_qubo,
    exact_one_auxiliary_parity_trade_certificate,
    exact_modular_qubo_farkas_certificate,
    factor_affine_cube_histogram,
    find_disjoint_cycle_trade,
    find_disjoint_subcube_trade,
    find_paired_affine_inverse_codebook,
    find_factored_affine_inverse_codebook,
    find_scaled_affine_inverse_codebook,
    gap_free_subset_sum_bases,
    gcd_class_retargeted_problem,
    limited_integer_basis,
    limited_residue_basis,
    optimize_affine_inverse_permutation_anf,
    prime_power_hensel_radix,
    prime_power_place_radix,
    qubo_energy,
    recover_prime_radix_weights,
    solve_prime_modular_linear_system,
    synthesize_existential_modular_multiplication_qubo,
    synthesize_existential_modular_multiplication_qubo_scipy,
    synthesize_normalized_existential_modular_multiplication_qubo,
    unit_retargeted_problem,
    unit_retargeted_affine_problem,
    verify_existential_modular_multiplication_qubo,
    verify_affine_modular_multiplication_qubo,
)


class DirectModularQuboTests(unittest.TestCase):
    def test_normalized_recovery_timeout_must_be_positive(self):
        problem = ExistentialModularMultiplicationProblem(
            3, 1, (1, 1), (1, 1)
        )
        with self.assertRaisesRegex(ValueError, "recovery timeout"):
            synthesize_normalized_existential_modular_multiplication_qubo(
                problem, 0, recovery_timeout=0
            )

    def test_modular_square_problem_uses_distinct_input_and_output_radices(self):
        problem = ExistentialModularSquareProblem(5, (1, 2, 2), (1, 3))
        self.assertEqual(problem.n, 5)
        self.assertEqual(set(problem.semantic_groups()), {
            (0, 0), (1, 1), (2, 4), (3, 4), (4, 1)
        })
        for semantic, rows in problem.semantic_groups().items():
            self.assertTrue(rows)
            self.assertTrue(all(problem.residues(row) == semantic for row in rows))
            self.assertTrue(all(problem.is_valid(row) for row in rows))

    def test_normalized_spin_conversion_preserves_every_energy(self):
        couplings = (
            Fraction(1, 4),
            Fraction(-1, 3),
            Fraction(1, 5),
            Fraction(1, 6),
            Fraction(-1, 7),
            Fraction(1, 8),
        )
        coefficients = _spin_qubo_to_boolean_coefficients(
            2, 1, couplings
        )
        recovered = _boolean_qubo_to_normalized_spin_couplings(
            coefficients, 2, 1
        )
        for actual, expected in zip(recovered, couplings):
            self.assertAlmostEqual(actual, float(expected))
        ratios = set()
        for row in itertools.product((0, 1), repeat=3):
            spins = tuple(2 * bit - 1 for bit in row)
            normalized = Fraction(1) + sum(
                couplings[index] * spins[index] for index in range(3)
            )
            offset = 3
            for first in range(3):
                for second in range(first + 1, 3):
                    normalized += (
                        couplings[offset] * spins[first] * spins[second]
                    )
                    offset += 1
            boolean = qubo_energy(coefficients, row[:2], row[2:])
            ratios.add(Fraction(boolean) / normalized)
        self.assertEqual(len(ratios), 1)
        self.assertGreater(next(iter(ratios)), 0)

    def test_direct_prime_power_top_gcd_product_qubo(self):
        expected = {
            (2, 6): (64, 32, (1, 2, 4, 8, 16, 32)),
            (3, 4): (
                81,
                27,
                (1, 2, 3, 6, 9, 18, 27, 54),
            ),
        }
        for (prime, exponent), (modulus, target, basis) in expected.items():
            with self.subTest(prime=prime, exponent=exponent):
                problem, encoding = (
                    direct_prime_power_top_gcd_product_qubo(
                        prime, exponent
                    )
                )
                self.assertEqual(problem.modulus, modulus)
                self.assertEqual(problem.target, target)
                self.assertEqual(problem.left_basis, basis)
                self.assertEqual(problem.right_basis, basis)
                self.assertEqual(encoding.nsubs, 0)
                self.assertLessEqual(
                    max(map(abs, encoding.coefficients)), 2
                )
                self.assertEqual(encoding.message, "verified")

        self.assertEqual(
            prime_power_hensel_radix(3, 4),
            (1, 2, 3, 6, 9, 18, 27, 54),
        )
        problem, retargeted = direct_prime_power_top_gcd_product_qubo(
            3, 4, target=54
        )
        self.assertEqual(problem.target, 54)
        self.assertEqual(retargeted.message, "verified")

        with self.assertRaisesRegex(ValueError, "prime"):
            prime_power_hensel_radix(4, 2)
        with self.assertRaisesRegex(ValueError, "top nonzero"):
            direct_prime_power_top_gcd_product_qubo(3, 4, target=9)

    def test_prime_power_place_radix_recovers_compact_catalog_families(self):
        self.assertEqual(
            prime_power_place_radix(5, ((1, 1, 2), (1, 1, 2))),
            (1, 1, 2, 5, 5, 10),
        )
        self.assertEqual(
            prime_power_place_radix(7, ((1, 1, 2, 3), (1, 2, 3))),
            (1, 1, 2, 3, 7, 14, 21),
        )
        self.assertEqual(
            prime_power_place_radix(3, ((1, 2),) * 4),
            (1, 2, 3, 6, 9, 18, 27, 54),
        )
        self.assertEqual(
            prime_power_place_radix(5, ((1, 1, 2),) * 3),
            (1, 1, 2, 5, 5, 10, 25, 25, 50),
        )
        with self.assertRaisesRegex(ValueError, "does not represent digit"):
            prime_power_place_radix(7, ((1, 2),))

    def test_direct_prime_exponent_product_qubo(self):
        for modulus in (3, 5, 7, 13, 29, 43, 127):
            targets = (1, modulus // 2, modulus - 1)
            encodings = [
                direct_prime_exponent_modular_multiplication_qubo(
                    modulus, target
                )
                for target in targets
            ]
            for encoding in encodings:
                self.assertEqual(encoding.verify(), (True, "verified"))
                self.assertEqual(
                    encoding.width, (modulus - 2).bit_length()
                )
                self.assertEqual(encoding.qubo.nsubs, 0)
            self.assertTrue(all(
                encoding.qubo.coefficients
                == encodings[0].qubo.coefficients
                for encoding in encodings
            ))

        encoding = direct_prime_exponent_modular_multiplication_qubo(43, 17)
        words = tuple(itertools.product((0, 1), repeat=encoding.width))
        for left in words:
            for right in words:
                is_zero = encoding.energy(left, right) == 0
                is_valid = (
                    encoding.left_residue(left)
                    * encoding.right_residue(right)
                    % 43
                    == 17
                )
                self.assertEqual(is_zero, is_valid)

        with self.assertRaisesRegex(ValueError, "primitive_root"):
            direct_prime_exponent_modular_multiplication_qubo(
                43, 1, primitive_root=1
            )

    def test_direct_power_two_exponent_product_qubo(self):
        for exponent in range(2, 13):
            modulus = 1 << exponent
            for target in (1, 3, modulus - 1):
                encoding = direct_power_of_two_exponent_product_qubo(
                    exponent, target
                )
                self.assertEqual(encoding.verify(), (True, "verified"))
                self.assertEqual(encoding.qubo.n, 2 * exponent - 2)
                self.assertEqual(encoding.qubo.nsubs, 0)
                self.assertLessEqual(
                    max(map(abs, encoding.qubo.coefficients)), 2
                )
                words = tuple(
                    itertools.product((0, 1), repeat=encoding.width)
                )
                if exponent > 7:
                    words = words[:8] + words[-8:]
                for left in words:
                    for right in words:
                        is_zero = encoding.energy(left, right) == 0
                        is_valid = (
                            encoding.left_residue(left)
                            * encoding.right_residue(right)
                            % modulus
                            == target % modulus
                        )
                        self.assertEqual(is_zero, is_valid)

        with self.assertRaisesRegex(ValueError, "odd"):
            direct_power_of_two_exponent_product_qubo(12, 2)

        large = direct_power_of_two_exponent_product_qubo(4096, 3)
        self.assertEqual(large.qubo.n, 8190)
        self.assertEqual(large.qubo.coefficients, ())
        self.assertEqual(len(large.qubo.sparse_terms), 12285)
        self.assertEqual(
            max(abs(term[2]) for term in large.qubo.sparse_terms), 2
        )

    def test_solver_free_affine_inverse_cube_at_prime_43(self):
        codebook = find_scaled_affine_inverse_codebook(43)
        self.assertIsInstance(codebook, AffineInverseCodebook)
        self.assertEqual(codebook.left_offset, 1)
        self.assertEqual(
            codebook.left_directions, (1, 2, 4, 4, 11, 19)
        )
        self.assertEqual(codebook.right_offset, 10)
        self.assertEqual(
            codebook.right_directions, (10, 20, 40, 40, 24, 18)
        )
        self.assertEqual(codebook.verify(), (True, "verified"))
        self.assertEqual(len(codebook.valid_rows()), 64)
        self.assertEqual(len(codebook.lifted_semantic_codebook()), 42)

        # The joint codebook is a new constructive result, but its canonical
        # representative projection is not itself a zero-auxiliary ideal
        # QUBO.  Keep that boundary executable rather than silently equating
        # inverse-multiset matching with quadratic exposure.
        trade = find_disjoint_cycle_trade(
            codebook.lifted_problem(),
            codebook.lifted_semantic_codebook(),
            cycle_lengths=(2,),
        )
        self.assertIsNotNone(trade)

    def test_affine_inverse_cube_family_scan(self):
        expected = {
            29: ((1, 2, 3, 7, 14), 2),
            31: ((1, 2, 4, 7, 15), 15),
            37: ((1, 2, 3, 4, 8, 17), 12),
            43: ((1, 2, 4, 4, 11, 19), 10),
            53: ((1, 2, 4, 7, 14, 23), 22),
            61: ((1, 2, 4, 7, 15, 30), 1),
            67: ((1, 1, 2, 4, 8, 16, 33), 2),
        }
        for modulus, (directions, offset) in expected.items():
            codebook = find_scaled_affine_inverse_codebook(modulus)
            self.assertIsNotNone(codebook)
            self.assertEqual(codebook.left_directions, directions)
            self.assertEqual(codebook.right_offset, offset)
            self.assertEqual(codebook.verify(), (True, "verified"))

        self.assertIsNone(find_scaled_affine_inverse_codebook(41))
        self.assertIsNone(find_paired_affine_inverse_codebook(41))

    def test_exact_affine_inverse_pairing_anf_optimization(self):
        codebook = find_scaled_affine_inverse_codebook(13)
        optimization = optimize_affine_inverse_permutation_anf(codebook)
        self.assertEqual(optimization.binary_fibers, 4)
        self.assertEqual(optimization.tested_permutations, 16)
        self.assertEqual(optimization.best_choice, 2)
        self.assertEqual(
            (
                optimization.max_anf_degree,
                optimization.unique_nonlinear_monomials,
                optimization.total_anf_terms,
            ),
            (3, 7, 30),
        )
        self.assertEqual(optimization.codebook.verify(), (True, "verified"))

    def test_exact_affine_cube_group_ring_factorization(self):
        codebook = find_factored_affine_inverse_codebook(43)
        self.assertIsNotNone(codebook)
        self.assertEqual(
            codebook.left_directions, (1, 2, 4, 4, 11, 19)
        )
        self.assertEqual(codebook.right_offset, 28)
        self.assertEqual(
            codebook.right_directions, (3, 3, 10, 18, 19, 20)
        )
        self.assertEqual(codebook.verify(), (True, "verified"))

        counts = [0] * 13
        for word in range(16):
            residue = (
                4
                + sum(
                    ((word >> bit) & 1) * direction
                    for bit, direction in enumerate((1, 2, 3, 5))
                )
            ) % 13
            counts[residue] += 1
        factorization = factor_affine_cube_histogram(13, counts, 4)
        self.assertIsNotNone(factorization)
        offset, directions = factorization
        reconstructed = [0] * 13
        for bits in itertools.product((0, 1), repeat=4):
            reconstructed[(offset + sum(
                bit * direction
                for bit, direction in zip(bits, directions)
            )) % 13] += 1
        self.assertEqual(reconstructed, counts)

        for modulus in (41, 47, 59):
            self.assertIsNone(find_factored_affine_inverse_codebook(modulus))

    def test_gap_free_subset_sum_basis_enumeration(self):
        bases = tuple(gap_free_subset_sum_bases(11, 4))
        self.assertEqual(bases[0], (1, 1, 3, 6))
        for basis in bases:
            represented = {
                sum(bit * weight for bit, weight in zip(bits, basis))
                for bits in itertools.product((0, 1), repeat=len(basis))
            }
            self.assertEqual(represented, set(range(12)))

    def test_gaussian_auxiliary_absorption_criterion(self):
        codebook = {
            residue: tuple((residue >> bit) & 1 for bit in range(3))
            for residue in range(7)
        }
        copied_bit = {
            residue: (word[0],) for residue, word in codebook.items()
        }
        copied = analyze_prime_radix_lift(7, codebook, copied_bit)
        self.assertIsNotNone(copied)
        self.assertEqual(copied.lift_forced_zero, (False,))

        nonlinear_bit = {
            residue: (word[0] * word[1],)
            for residue, word in codebook.items()
        }
        nonlinear = analyze_prime_radix_lift(7, codebook, nonlinear_bit)
        self.assertIsNotNone(nonlinear)
        self.assertEqual(nonlinear.lift_forced_zero, (True,))

    def test_exact_prime_field_gaussian_elimination(self):
        solution = solve_prime_modular_linear_system(
            ((1, 1, 0), (0, 1, 1)),
            (2, 3),
            5,
        )
        self.assertIsNotNone(solution)
        self.assertEqual(solution.rank, 2)
        self.assertEqual(len(solution.nullspace), 1)
        for row, result in zip(((1, 1, 0), (0, 1, 1)), (2, 3)):
            self.assertEqual(
                sum(value * weight for value, weight in zip(
                    row, solution.particular
                )) % 5,
                result,
            )
            self.assertEqual(
                sum(value * weight for value, weight in zip(
                    row, solution.nullspace[0]
                )) % 5,
                0,
            )
        self.assertIsNone(solve_prime_modular_linear_system(
            ((1,), (1,)), (0, 1), 5
        ))
        with self.assertRaisesRegex(ValueError, "prime"):
            solve_prime_modular_linear_system(((1,),), (1,), 6)

    def test_gaussian_recovery_of_expanded_prime_radices(self):
        path = (
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
            / "legacy_modular_qubo_cache.json"
        )
        entries = load_modular_cache(path)

        for modulus in (29, 31, 37, 41):
            value = entries[modulus, 1, False]
            left_width, right_width = value[:2]
            left_codebook = {}
            right_codebook = {}
            for left_word, right_word, _auxiliary in value[5]:
                left_bits = tuple(
                    (left_word >> index) & 1
                    for index in range(left_width)
                )
                right_bits = tuple(
                    (right_word >> index) & 1
                    for index in range(right_width)
                )
                left_residue = sum(
                    bit * weight
                    for bit, weight in zip(left_bits, value[2])
                ) % modulus
                right_residue = sum(
                    bit * weight
                    for bit, weight in zip(right_bits, value[3])
                ) % modulus
                left_codebook.setdefault(left_residue, left_bits)
                right_codebook.setdefault(right_residue, right_bits)

            left = recover_prime_radix_weights(modulus, left_codebook)
            right = recover_prime_radix_weights(modulus, right_codebook)
            self.assertIsNotNone(left)
            self.assertIsNotNone(right)
            self.assertEqual(left.particular, value[2])
            self.assertEqual(right.particular, value[3])
            self.assertEqual(left.rank, left_width)
            self.assertEqual(right.rank, right_width)
            self.assertEqual(left.nullspace, ())
            self.assertEqual(right.nullspace, ())

    def test_checked_in_calibration_certificates(self):
        result_directory = (
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
        )
        certificates = sorted(result_directory.glob("*-l1.json"))
        self.assertGreaterEqual(len(certificates), 10)
        for certificate in certificates:
            data = json.loads(certificate.read_text(encoding="utf-8"))
            problem = ExistentialModularMultiplicationProblem(
                data["modulus"],
                data["target"],
                tuple(data["left_basis"]),
                tuple(data["right_basis"]),
            )
            verified, message, _witnesses = (
                verify_existential_modular_multiplication_qubo(
                    problem,
                    data["coefficients"],
                    data["auxiliary_bits"],
                )
            )
            self.assertTrue(verified, f"{certificate.name}: {message}")

    def test_solver_free_exact_codebook_construction(self):
        result_directory = (
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
        )
        for certificate in sorted(result_directory.glob("*-l1.json")):
            data = json.loads(certificate.read_text(encoding="utf-8"))
            problem = ExistentialModularMultiplicationProblem(
                data["modulus"],
                data["target"],
                tuple(data["left_basis"]),
                tuple(data["right_basis"]),
            )
            codebook = {
                tuple(semantic): tuple(original)
                for semantic, original, _auxiliary
                in data["zero_witnesses"]
            }
            encoding = direct_codebook_modular_multiplication_qubo(
                problem, codebook, max_iterations=10_000
            )
            self.assertEqual(
                encoding.status, "sat", f"{certificate.name}: {encoding.message}"
            )
            self.assertTrue(all(
                isinstance(coefficient, int)
                for coefficient in encoding.coefficients
            ))
            verified, message, _witnesses = (
                verify_existential_modular_multiplication_qubo(
                    problem, encoding.coefficients, encoding.nsubs
                )
            )
            self.assertTrue(verified, f"{certificate.name}: {message}")

    def test_limited_bases_cover_exact_interval(self):
        for maximum in range(33):
            basis = limited_integer_basis(maximum)
            represented = {
                sum(bit * weight for bit, weight in zip(bits, basis))
                for bits in itertools.product((0, 1), repeat=len(basis))
            }
            self.assertEqual(represented, set(range(maximum + 1)))

        self.assertEqual(
            list(covering_residue_bases(13, 4)),
            [
                (1, 2, 3, 6),
                (1, 2, 3, 7),
                (1, 2, 4, 5),
                (1, 2, 4, 6),
                (1, 2, 4, 7),
                (1, 2, 4, 8),
            ],
        )

    def test_canonical_gcd_target_classes(self):
        for modulus in range(2, 40):
            for target in range(modulus):
                divisor, unit = canonical_modular_target(modulus, target)
                self.assertEqual(divisor, __import__("math").gcd(modulus, target))
                self.assertEqual(__import__("math").gcd(modulus, unit), 1)
                self.assertEqual(divisor * unit % modulus, target)

    def test_gcd_class_retargeting_preserves_raw_witnesses(self):
        for modulus in range(2, 20):
            basis = limited_residue_basis(modulus)
            for target in range(modulus):
                divisor, _unit = canonical_modular_target(modulus, target)
                base = ExistentialModularMultiplicationProblem(
                    modulus, divisor, basis, basis
                )
                retargeted = gcd_class_retargeted_problem(
                    modulus, target, basis, basis
                )
                for original in itertools.product(
                    (0, 1), repeat=retargeted.n
                ):
                    self.assertEqual(
                        base.is_valid(original),
                        retargeted.is_valid(original),
                    )

    def test_wrapped_basis_orbits_and_exact_quadratic_trades(self):
        bases = tuple(covering_residue_bases(31, 5, wrap=True))
        orbits = covering_residue_basis_orbits(31, 5, wrap=True)
        self.assertEqual(len(bases), 96)
        self.assertEqual(len(orbits), 4)
        self.assertEqual(
            canonical_unit_scaled_basis(31, (2, 4, 8, 16, 30)),
            (1, 2, 4, 8, 15),
        )

        cycle_problem = ExistentialModularMultiplicationProblem(
            31, 1, (1, 2, 4, 8, 16), (1, 2, 4, 8, 16)
        )
        cycle = find_disjoint_cycle_trade(
            cycle_problem,
            cycle_problem.canonical_codebook("lexicographic"),
        )
        self.assertIsNotNone(cycle)
        self.assertTrue(all(cycle_problem.is_valid(row)
                            for row in cycle.zero_rows))
        self.assertTrue(all(not cycle_problem.is_valid(row)
                            for row in cycle.invalid_rows))
        certificate = exact_modular_qubo_farkas_certificate(
            cycle_problem,
            tuple((row, ()) for row in cycle.zero_rows),
        )
        self.assertIsNotNone(certificate)
        self.assertGreater(certificate.contradiction, 0)

        subcube_problem = ExistentialModularMultiplicationProblem(
            31, 1, (1, 2, 4, 8, 16), (5, 9, 10, 18, 20)
        )
        codebook = subcube_problem.canonical_codebook("lexicographic")
        self.assertIsNone(find_disjoint_cycle_trade(subcube_problem, codebook))
        self.assertIsNotNone(
            find_disjoint_subcube_trade(subcube_problem, codebook)
        )

        exhaustive = json.loads((
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
            / "n31-k1-width5-wrap-exhaustive.json"
        ).read_text(encoding="utf-8"))
        self.assertEqual(exhaustive["status"], "unsat")
        self.assertEqual(exhaustive["tested_codebooks"], 1302)
        self.assertEqual(exhaustive["cycle_trade_codebooks"], 1300)
        self.assertEqual(exhaustive["subcube_trade_codebooks"], 2)
        self.assertEqual(exhaustive["lp_codebooks"], 0)

    def test_binary_29_one_auxiliary_parity_lower_bound(self):
        basis = (1, 2, 4, 8, 16)
        problem = ExistentialModularMultiplicationProblem(
            29, 1, basis, basis
        )
        certificate = exact_one_auxiliary_parity_trade_certificate(
            problem, problem.canonical_codebook("lexicographic")
        )
        self.assertIsNotNone(certificate)
        self.assertEqual(len(certificate.equations), 17)
        self.assertEqual(certificate.contradiction_equations, (0, 1, 2))
        contradiction = [
            certificate.equations[index]
            for index in certificate.contradiction_equations
        ]
        occurrences = {}
        for equation in contradiction:
            for semantic in equation:
                occurrences[semantic] = occurrences.get(semantic, 0) + 1
        self.assertTrue(all(count % 2 == 0
                            for count in occurrences.values()))
        self.assertEqual(len(contradiction) % 2, 1)

        # The binary radix has only sixteen possible representative
        # codebooks.  Every one has an exact GF(2) contradiction, so this is
        # a lower bound for the complete radix rather than one policy.
        groups = problem.semantic_groups()
        semantics = sorted(groups)
        checked = 0
        for representatives in itertools.product(*(
            groups[semantic] for semantic in semantics
        )):
            codebook = dict(zip(semantics, representatives))
            self.assertIsNotNone(
                exact_one_auxiliary_parity_trade_certificate(
                    problem, codebook
                )
            )
            checked += 1
        self.assertEqual(checked, 16)

    def test_direct_power_of_two_unit_product(self):
        for exponent in range(2, 13):
            modulus = 1 << exponent
            targets = (
                (1, modulus - 1)
                if exponent < 7 else
                (1, 43)
                if exponent in (7, 8) else
                (43,)
            )
            for target in targets:
                problem, encoding = (
                    direct_power_of_two_unit_product_qubo(exponent, target)
                )
                self.assertEqual(problem.modulus, modulus)
                self.assertEqual(problem.target, target)
                self.assertEqual(encoding.nsubs, 0)
                if exponent <= 8:
                    verified, message, witnesses = (
                        verify_existential_modular_multiplication_qubo(
                            problem, encoding.coefficients, encoding.nsubs
                        )
                    )
                    self.assertTrue(verified, message)
                    self.assertEqual(len(witnesses), modulus // 2)
                else:
                    self.assertEqual(
                        len(encoding.zero_witnesses), modulus // 2
                    )
                    for semantic, original, auxiliary in (
                        encoding.zero_witnesses
                    ):
                        self.assertEqual(auxiliary, ())
                        self.assertEqual(
                            problem.residues(original), semantic
                        )
                        self.assertEqual(
                            qubo_energy(
                                encoding.coefficients,
                                original,
                                auxiliary,
                            ),
                            0,
                        )

        target_one, encoding_one = (
            direct_power_of_two_affine_unit_product_qubo(9, 1)
        )
        retargeted, encoding_43 = (
            direct_power_of_two_affine_unit_product_qubo(9, 43)
        )
        self.assertEqual(retargeted.target, 43)
        self.assertEqual(encoding_one.coefficients, encoding_43.coefficients)
        self.assertTrue(all(
            retargeted.is_valid(original)
            for _semantic, original, _auxiliary in encoding_43.zero_witnesses
        ))

        retargeted_again = unit_retargeted_affine_problem(target_one, 43)
        self.assertEqual(retargeted_again, retargeted)
        self.assertEqual(
            set(retargeted_again.semantic_groups()),
            {
                (unit, 43 * pow(unit, -1, 512) % 512)
                for unit in range(1, 512, 2)
            },
        )
        with self.assertRaises(ValueError):
            unit_retargeted_affine_problem(target_one, 2)

        problem, encoding = direct_power_of_two_unit_product_qubo(7)
        self.assertEqual(len(problem.left_basis), 8)
        self.assertEqual(len(problem.right_basis), 7)
        self.assertIn("majority radix lift", encoding.message)

        problem, encoding = direct_power_of_two_unit_product_qubo(8)
        self.assertEqual(len(problem.left_basis), 10)
        self.assertEqual(len(problem.right_basis), 8)
        self.assertEqual(
            problem.left_basis,
            (163, 86, 204, 200, 240, 224, 192, 128, 64, 128),
        )
        self.assertEqual(
            problem.right_basis,
            (11, 254, 4, 248, 16, 32, 64, 128),
        )
        self.assertEqual(encoding.nsubs, 0)
        self.assertEqual(encoding.n, 18)
        self.assertEqual(max(map(abs, encoding.coefficients)), 2)
        self.assertIn("max-Q=2", encoding.message)

        expected_sizes = {
            9: (13, 9, 22),
            10: (16, 10, 26),
            11: (21, 11, 32),
            12: (26, 12, 38),
        }
        for exponent, (left, right, total) in expected_sizes.items():
            problem, encoding = direct_power_of_two_unit_product_qubo(
                exponent
            )
            self.assertEqual(len(problem.left_basis), left)
            self.assertEqual(len(problem.right_basis), right)
            self.assertEqual(encoding.n + encoding.nsubs, total)
            self.assertEqual(encoding.nsubs, 0)
            self.assertIn("inverse polynomial", encoding.message)
            self.assertLessEqual(
                max(abs(coefficient) for coefficient in encoding.coefficients),
                11 if exponent == 12 else 5,
            )
        _problem, target_one = direct_power_of_two_unit_product_qubo(12, 1)
        _problem, retargeted = direct_power_of_two_unit_product_qubo(12, 43)
        self.assertEqual(target_one.coefficients, retargeted.coefficients)
        power_4096, _encoding = direct_power_of_two_unit_product_qubo(12, 1)
        self.assertEqual(
            power_4096.right_basis,
            (
                1, 2, 4, 8, 16, 32,
                64, 128, 256, 512, 1024, 2048,
            ),
        )

    def test_affine_dyadic_unit_leaf_removes_fixed_parity_bits(self):
        expected = {
            7: (13, 3),
            8: (16, 2),
            9: (20, 3),
            10: (24, 4),
        }
        for exponent, (variables, max_coefficient) in expected.items():
            with self.subTest(exponent=exponent):
                problem, encoding = (
                    direct_power_of_two_affine_unit_product_qubo(exponent)
                )
                self.assertEqual(problem.n, variables)
                self.assertEqual(encoding.nsubs, 0)
                self.assertEqual(
                    max(map(abs, encoding.coefficients)), max_coefficient
                )
                self.assertEqual(
                    len(encoding.zero_witnesses), 1 << (exponent - 1)
                )
                for semantic, original, auxiliary in encoding.zero_witnesses:
                    self.assertEqual(problem.residues(original), semantic)
                    self.assertEqual(
                        qubo_energy(
                            encoding.coefficients, original, auxiliary
                        ),
                        0,
                    )
                if exponent <= 8:
                    verified, message, _witnesses = (
                        verify_affine_modular_multiplication_qubo(
                            problem, encoding.coefficients
                        )
                    )
                    self.assertTrue(verified, message)

    def test_affine_dyadic_r9_beats_three_r_minus_six_at_maxq2(self):
        problem, encoding = (
            direct_power_of_two_affine_unit_product_qubo_q2(9)
        )
        self.assertEqual(problem.n, 20)
        self.assertLess(problem.n, 3 * 9 - 6)
        self.assertEqual(len(problem.left_basis), 12)
        self.assertEqual(len(problem.right_basis), 8)
        self.assertEqual(max(map(abs, encoding.coefficients)), 2)
        verified, message, witnesses = (
            verify_affine_modular_multiplication_qubo(
                problem, encoding.coefficients
            )
        )
        self.assertTrue(verified, message)
        self.assertEqual(len(witnesses), 256)

    def test_direct_power_of_two_shared_and_dag_through_exponent_twenty_six(
        self,
    ):
        expected_totals = {
            13: 66,
            14: 80,
            15: 96,
            16: 114,
            17: 135,
            18: 163,
            19: 194,
            20: 231,
            21: 274,
            22: 325,
            23: 384,
            24: 454,
            25: 534,
            26: 628,
        }
        for exponent, total in expected_totals.items():
            with self.subTest(exponent=exponent):
                problem, encoding = direct_power_of_two_unit_product_qubo(
                    exponent, 43
                )
                self.assertEqual(encoding.n, total)
                self.assertEqual(encoding.nsubs, 0)
                self.assertEqual(len(problem.right_basis), exponent)
                self.assertLessEqual(
                    max(map(abs, encoding.coefficients)), 3
                )
                self.assertEqual(encoding.zero_witnesses, ())
                self.assertIn("shared AND DAG", encoding.message)

    def test_direct_power_of_two_dyadic_q2_lift(self):
        for exponent in range(2, 13):
            targets = (1, 3) if exponent >= 8 else (1,)
            for target in targets:
                with self.subTest(exponent=exponent, target=target):
                    problem, encoding = (
                        direct_power_of_two_unit_product_qubo_q2(
                            exponent, target
                        )
                    )
                    self.assertEqual(encoding.nsubs, 0)
                    self.assertLessEqual(
                        max(map(abs, encoding.coefficients[:-1])), 2
                    )
                    self.assertEqual(
                        len(encoding.zero_witnesses), 1 << (exponent - 1)
                    )
                    for semantic, original, auxiliary in (
                        encoding.zero_witnesses
                    ):
                        self.assertEqual(auxiliary, ())
                        self.assertEqual(problem.residues(original), semantic)
                        self.assertEqual(
                            semantic[0] * semantic[1] % problem.modulus,
                            target % problem.modulus,
                        )
                        self.assertEqual(
                            qubo_energy(encoding.coefficients, original, ()),
                            0,
                        )
        problem, encoding = direct_power_of_two_unit_product_qubo_q2(8)
        self.assertEqual(
            problem.left_basis,
            (163, 86, 204, 200, 240, 224, 192, 128, 64, 128),
        )
        self.assertEqual(encoding.n, 18)
        self.assertIn("exact max-Q=2 complement gauge", encoding.message)

        problem, encoding = direct_power_of_two_unit_product_qubo_q2(9)
        self.assertEqual(problem.right_basis[:5], (29, 508, 504, 496, 32))
        self.assertEqual(encoding.n, 22)
        self.assertLessEqual(max(map(abs, encoding.coefficients[:-1])), 2)
        self.assertIn("trace-sector relation cell", encoding.message)

        problem, encoding = direct_power_of_two_unit_product_qubo_q2(10)
        self.assertEqual(problem.right_basis[:5], (61, 1020, 1016, 1008, 992))
        self.assertEqual(encoding.n, 27)
        self.assertEqual(encoding.nsubs, 0)
        self.assertLessEqual(max(map(abs, encoding.coefficients)), 2)
        self.assertIn("split-product trace-sector", encoding.message)

        expected_sizes = {11: 55, 12: 64}
        for exponent, size in expected_sizes.items():
            with self.subTest(routed_exponent=exponent):
                problem, encoding = (
                    direct_power_of_two_unit_product_qubo_q2(exponent)
                )
                self.assertEqual(encoding.n, size)
                self.assertEqual(encoding.nsubs, 0)
                self.assertLessEqual(max(map(abs, encoding.coefficients)), 2)
                self.assertEqual(
                    len(encoding.zero_witnesses), 1 << (exponent - 1)
                )

    def test_arbitrary_expanded_power_two_inverse_chart(self):
        with self.assertRaisesRegex(ValueError, "cover every even residue"):
            direct_power_of_two_unit_product_qubo_q2_chart(
                8, (2, 2, 2, 2, 2, 2, 2, 2)
            )
        directions = (22, 156, 8, 16, 32, 64, 128, 224)
        problem, encoding = direct_power_of_two_unit_product_qubo_q2_chart(
            8, directions, 43
        )
        self.assertEqual(problem.modulus, 256)
        self.assertEqual(encoding.n, 26)
        self.assertEqual(encoding.nsubs, 0)
        self.assertEqual(max(map(abs, encoding.coefficients[:-1])), 2)
        self.assertEqual(len(encoding.zero_witnesses), 256)
        self.assertEqual(
            {
                semantic for semantic, _original, _auxiliary
                in encoding.zero_witnesses
            },
            {
                (value, 43 * pow(value, -1, 256) % 256)
                for value in range(1, 256, 2)
            },
        )
        balanced_4096, _encoding = (
            direct_power_of_two_unit_product_qubo_q2(12)
        )
        self.assertEqual(
            balanced_4096.right_basis[:3], (1, 1, 1)
        )
        self.assertEqual(balanced_4096.right_basis[3:5], (6, 6))

        expected_dag_sizes = {
            13: 82, 14: 108, 15: 136, 20: 389, 26: 1138
        }
        for exponent, size in expected_dag_sizes.items():
            with self.subTest(coefficient_two_dag_exponent=exponent):
                problem, encoding = (
                    direct_power_of_two_unit_product_qubo_q2(exponent, 43)
                )
                self.assertEqual(problem.modulus, 1 << exponent)
                self.assertEqual(encoding.n, size)
                self.assertEqual(encoding.nsubs, 0)
                self.assertLessEqual(max(map(abs, encoding.coefficients)), 2)
                self.assertEqual(
                    len(encoding.zero_witnesses),
                    (1 << (exponent - 1)) if exponent <= 14 else 0,
                )

        dense_problem, dense = direct_power_of_two_unit_product_qubo_q2(24)
        sparse_problem, sparse = (
            direct_power_of_two_unit_product_qubo_q2_sparse(24)
        )
        self.assertEqual(dense_problem, sparse_problem)
        self.assertEqual(sparse.coefficients, ())
        self.assertEqual(sparse.sparse_constant, dense.coefficients[-1])
        dense_terms = {
            (index, index): value
            for index, value in enumerate(
                dense.coefficients[:dense_problem.n]
            ) if value
        }
        pair_cursor = dense_problem.n
        for first, second in itertools.combinations(
            range(dense_problem.n), 2
        ):
            value = dense.coefficients[pair_cursor]
            if value:
                dense_terms[first, second] = value
            pair_cursor += 1
        self.assertEqual(
            dense_terms,
            {(first, second): value
             for first, second, value in sparse.sparse_terms},
        )
        extended_problem, extended = (
            direct_power_of_two_unit_product_qubo_q2_sparse(30)
        )
        self.assertEqual(extended_problem.n, 2196)
        self.assertEqual(extended.nsubs, 0)
        self.assertLessEqual(
            max(abs(value) for _first, _second, value
                in extended.sparse_terms),
            2,
        )

        # Exhaust every free input at the first generalized exponent and
        # independently reconstruct the monomial-coordinate ordering.
        exponent = 13
        modulus = 1 << exponent
        problem, encoding = direct_power_of_two_unit_product_qubo(
            exponent, 43
        )
        free_count = exponent - 1
        coefficients = [
            pow(1 + 2 * mask, -1, modulus)
            for mask in range(1 << free_count)
        ]
        for bit in range(free_count):
            coordinate = 1 << bit
            for mask in range(1 << free_count):
                if mask & coordinate:
                    coefficients[mask] = (
                        coefficients[mask]
                        - coefficients[mask ^ coordinate]
                    ) % modulus
        support = tuple(
            mask for mask, coefficient in enumerate(coefficients)
            if coefficient
        )
        for word in range(1 << free_count):
            left = tuple(
                int(word & monomial == monomial)
                for monomial in support
            )
            right = (
                1,
                *((word >> bit) & 1 for bit in range(free_count)),
            )
            original = left + right
            self.assertEqual(
                problem.residues(original)[0]
                * problem.residues(original)[1] % modulus,
                43,
            )
            self.assertEqual(
                qubo_energy(encoding.coefficients, original, ()), 0
            )

    def test_recovered_expanded_radix_certificates(self):
        path = (
            Path(__file__).parents[1]
            / "research_results"
            / "fixed_modular_qubo"
            / "legacy_modular_qubo_cache.json"
        )
        entries = load_modular_cache(path)
        expected = {
            29: ((1, 1, 1, 4, 7, 14), (1, 1, 1, 4, 7, 14)),
            31: ((1, 1, 1, 4, 8, 15), (1, 2, 2, 4, 6, 15)),
            37: ((1, 2, 3, 4, 9, 18), (1, 2, 3, 4, 9, 18)),
            41: ((1, 2, 3, 6, 10, 19), (1, 1, 3, 5, 10, 21)),
            64: ((1, 2, 4, 8, 16, 32), (8, 12, 16, 19, 22, 32)),
        }
        for modulus, bases in expected.items():
            value = entries[modulus, 1, False]
            self.assertEqual((value[2], value[3]), bases)
            problem = ExistentialModularMultiplicationProblem(
                modulus, 1, value[2], value[3]
            )
            verified, message, witnesses = (
                verify_existential_modular_multiplication_qubo(
                    problem, value[6], 0
                )
            )
            self.assertTrue(verified, message)
            self.assertEqual(len(witnesses), len(problem.semantic_groups()))

    def test_direct_linear_congruence(self):
        for width in range(1, 7):
            weights = tuple(1 << index for index in range(width))
            for modulus in range(2, min(9, 1 << width) + 1):
                for target in range(modulus):
                    encoding = direct_linear_congruence_qubo(
                        weights, modulus, target
                    )
                    for original in itertools.product((0, 1), repeat=width):
                        value = sum(
                            bit * weight for bit, weight in zip(original, weights)
                        )
                        energies = [
                            qubo_energy(encoding.coefficients, original, auxiliary)
                            for auxiliary in itertools.product(
                                (0, 1), repeat=encoding.nsubs
                            )
                        ]
                        if value % modulus == target:
                            self.assertEqual(min(energies), 0)
                        else:
                            self.assertGreater(min(energies), 0)
                        self.assertGreaterEqual(min(energies), 0)

    def test_direct_one_hot_multiplication(self):
        for modulus in range(2, 6):
            for target in range(modulus):
                encoding = direct_one_hot_modular_multiplication_qubo(
                    modulus, target
                )
                for left in range(1 << modulus):
                    for right in range(1 << modulus):
                        original = tuple(
                            (left >> index) & 1 for index in range(modulus)
                        ) + tuple(
                            (right >> index) & 1 for index in range(modulus)
                        )
                        energy = qubo_energy(encoding.coefficients, original)
                        valid = (
                            left.bit_count() == 1
                            and right.bit_count() == 1
                            and ((left.bit_length() - 1)
                                 * (right.bit_length() - 1)) % modulus
                            == target
                        )
                        self.assertEqual(energy == 0, valid)
                        self.assertGreaterEqual(energy, 0)

    def test_direct_prime_zero_product(self):
        for modulus in (2, 3, 5, 7, 11):
            basis = limited_residue_basis(modulus)
            encoding = direct_prime_zero_product_qubo(
                modulus, basis, basis
            )
            problem = ExistentialModularMultiplicationProblem(
                modulus, 0, basis, basis
            )
            verified, message, _witnesses = (
                verify_existential_modular_multiplication_qubo(
                    problem, encoding.coefficients, 0
                )
            )
            self.assertTrue(verified, message)

    @unittest.skipUnless(
        importlib.util.find_spec("scipy"), "SciPy is not installed"
    )
    def test_continuous_coefficient_synthesis(self):
        problem = ExistentialModularMultiplicationProblem(
            3, 1, (1, 1), (1, 1)
        )
        for auxiliary_bits in (0, 1):
            result = synthesize_existential_modular_multiplication_qubo_scipy(
                problem, auxiliary_bits, timeout=30
            )
            self.assertEqual(result.status, "sat")
            verified, message, _witnesses = (
                verify_existential_modular_multiplication_qubo(
                    problem, result.coefficients, auxiliary_bits
                )
            )
            self.assertTrue(verified, message)

    @unittest.skipUnless(
        importlib.util.find_spec("scipy"), "SciPy is not installed"
    )
    def test_fixed_lifted_codebook_preserves_auxiliary_coloring(self):
        problem = ExistentialModularMultiplicationProblem(
            13, 1, limited_residue_basis(13), limited_residue_basis(13)
        )
        discovered = synthesize_existential_modular_multiplication_qubo_scipy(
            problem, 1, timeout=30
        )
        self.assertEqual(discovered.status, "sat")
        original_codebook = {
            semantic: original
            for semantic, original, _auxiliary in discovered.zero_witnesses
        }
        auxiliary_codebook = {
            semantic: auxiliary
            for semantic, _original, auxiliary in discovered.zero_witnesses
        }
        self.assertTrue(any(auxiliary[0] for auxiliary in auxiliary_codebook.values()))

        recovered = synthesize_existential_modular_multiplication_qubo_scipy(
            problem,
            1,
            coefficient_bound=None,
            timeout=30,
            fixed_codebook=original_codebook,
            fixed_auxiliary_codebook=auxiliary_codebook,
        )
        self.assertEqual(recovered.status, "sat")
        for semantic in original_codebook:
            self.assertEqual(
                qubo_energy(
                    recovered.coefficients,
                    original_codebook[semantic],
                    auxiliary_codebook[semantic],
                ),
                0,
            )

    @unittest.skipUnless(
        importlib.util.find_spec("gurobipy"), "Gurobi is not installed"
    )
    def test_existential_semantics_and_small_synthesis(self):
        problem = ExistentialModularMultiplicationProblem(
            3, 1, limited_residue_basis(3), limited_residue_basis(3)
        )
        result = synthesize_existential_modular_multiplication_qubo(
            problem, 0, timeout=30
        )
        self.assertEqual(result.status, "sat")
        verified, message, witnesses = (
            verify_existential_modular_multiplication_qubo(
                problem, result.coefficients, 0
            )
        )
        self.assertTrue(verified, message)
        self.assertEqual(
            {semantic for semantic, _original, _auxiliary in witnesses},
            {(1, 1), (2, 2)},
        )

        filtered = synthesize_existential_modular_multiplication_qubo(
            problem,
            0,
            timeout=30,
            selector_formulation="big-m",
            lp_prefilter=True,
            relaxation_timeout=10,
        )
        self.assertEqual(filtered.status, "sat")

        fixed = synthesize_existential_modular_multiplication_qubo(
            problem,
            0,
            timeout=30,
            fixed_codebook=problem.canonical_codebook("minimum_hamming"),
        )
        self.assertEqual(fixed.status, "sat")

        retargeted = unit_retargeted_problem(
            3, 2, problem.left_basis, problem.right_basis
        )
        verified, message, _witnesses = (
            verify_existential_modular_multiplication_qubo(
                retargeted, result.coefficients, 0
            )
        )
        self.assertTrue(verified, message)


if __name__ == "__main__":
    unittest.main()

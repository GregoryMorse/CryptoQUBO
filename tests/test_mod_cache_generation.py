import itertools
import json
import math
import tempfile
import unittest
from types import SimpleNamespace
from pathlib import Path

from sat_qubo.factoring_qubo import get_qubo_ilp_mul_mod_n_eq_k
from sat_qubo.modular_cache import (
    compose_crt_cache_entry,
    DEFAULT_MODULAR_CACHE,
    DEFAULT_MODULAR_SUMMARY,
    is_prime_power_modulus,
    load_modular_cache,
    modular_cache_summary,
)
from sat_qubo.modular_qubo import (
    direct_power_of_two_unit_product_qubo,
    direct_power_of_two_wrapped_affine_unit_product_qubo,
    ExistentialModularMultiplicationProblem,
    qubo_energy,
    verify_existential_modular_multiplication_qubo,
)
from scripts.generate_qubo_mod_cache import (
    MAX_TOTAL_VARIABLES_PER_MODULUS_BIT,
    admitted_finite_frontier_entry,
    basis_catalog_entries,
    canonicalize_product_target_entries,
    cache_entry_score,
    compact_entries,
    load_fixed_search_certificate,
    load_fixed_square_search_certificate,
    load_scan_certificates,
    load_square_scan_certificates,
    merge_best_entries,
    rebuild_complete_zero_minterms,
    regenerate,
    reject_inefficient_entries,
)
from scripts.retry_modular_basis_catalog_timeouts import command_for

soldict = load_modular_cache()


def derived_composite_entry(modulus, target=1, square=False):
    return compose_crt_cache_entry(
        soldict, modulus, target=target, square=square
    )


class ModularCacheGenerationTests(unittest.TestCase):
    def test_product_cache_has_one_target_per_unit_orbit(self):
        import math

        self.assertFalse([
            key for key in soldict
            if not key[2] and key[1] not in (0, math.gcd(key[0], key[1]))
        ])

    def test_noncanonical_product_entry_is_rebased_to_gcd_class(self):
        entry = (3, 3, (1, 2, 4), (1, 2, 4), (), (), [1, -1], [])
        normalized = canonicalize_product_target_entries({
            (7, 3, False): entry,
        })
        self.assertEqual(list(normalized), [(7, 1, False)])
        self.assertEqual(normalized[(7, 1, False)][3], (5, 3, 6))
        self.assertEqual(normalized[(7, 1, False)][6], entry[6])

    def test_exact_target_lookup_retargets_canonical_cached_leaf(self):
        for modulus, target in ((7, 3), (16, 12)):
            entry = get_qubo_ilp_mul_mod_n_eq_k(
                modulus, target, square=False
            )
            problem = ExistentialModularMultiplicationProblem(
                modulus, target, tuple(entry[2]), tuple(entry[3])
            )
            valid, message, _witnesses = (
                verify_existential_modular_multiplication_qubo(
                    problem, entry[6], len(entry[7])
                )
            )
            self.assertTrue(valid, message)

    def test_verified_basis_catalog_certificate_is_importable(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "basis.jsonl"
            path.write_text(json.dumps({
                "status": "sat",
                "mode": "product",
                "modulus": 2,
                "target": 1,
                "left_basis": [1],
                "right_basis": [1],
                "coefficients": [0, 0, -1, 1],
            }) + "\n", encoding="utf-8")
            entries = basis_catalog_entries(path)
        self.assertIn((2, 1, False), entries)
        self.assertEqual(entries[(2, 1, False)][6], [0, 0, -1, 1])

    def test_incremental_research_scan_skips_older_artifacts(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "old.json"
            path.write_text("{}", encoding="utf-8")
            entries = compact_entries(
                Path(directory), modified_after=path.stat().st_mtime
            )
        # Solver-free families remain available even when no artifact is new.
        self.assertIn((128, 1, False), entries)

    def test_bounded_retry_preserves_original_coefficient_bound(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scan.summary.json"
            path.write_text(json.dumps({
                "complete": True,
                "status_counts": {"timeout": 1},
                "modulus": 29,
                "mode": "product",
                "target": 1,
                "width": 5,
                "right_width": 6,
                "basis_family": "complete-all",
                "right_basis_family": "complete-all",
                "boundary_offsets": [0, 1],
                "shards": 8,
                "shard_index": 0,
                "coefficient_bound": 8,
            }), encoding="utf-8")
            args = SimpleNamespace(
                include_incomplete=False,
                statuses=("timeout",),
                scanner=Path("scanner.py"),
                coefficient_bound=None,
                relaxation_timeout=10,
                integer_timeout=60,
                polish_timeout=0,
            )
            command = command_for(path, args)
        self.assertEqual(
            command[command.index("--coefficient-bound") + 1], "8"
        )

    def test_partial_standalone_certificate_is_not_catalog_importable(self):
        payload = {
            "status": "core_sat",
            "modulus": 5,
            "target": 1,
            "left_basis": [1, 1, 2],
            "right_basis": [1, 1, 2],
            "auxiliary_bits": 0,
            "coefficients": [1],
        }
        self.assertEqual(load_fixed_search_certificate(payload), {})

    @staticmethod
    def decode(raw, coefficients):
        return sum(
            coefficient
            for index, coefficient in enumerate(coefficients)
            if raw & (1 << index)
        )

    def test_cache_contains_only_compact_entries(self):
        # Coefficient polishing can create several valid raw zero words for a
        # semantic fiber.  The cache now records that complete zero set rather
        # than a single representative, so allow the modest metadata growth
        # while retaining a tight guard against dense auxiliary fallbacks.
        # The finite16384/32768 proofs retain ALL24576new raw zeros,not a
        # selector fallback. Budget their explicit witness metadata while
        # retaining the original2MBtripwire for the rest of the catalog.
        witness_budget=sum(96*(m//2)for m in(16384,32768)if(m,1,False)in soldict)
        self.assertLess(DEFAULT_MODULAR_CACHE.stat().st_size,2_000_000+witness_budget)
        for m in(16384,32768):
            if(m,1,False)in soldict:self.assertEqual(len(soldict[m,1,False][5]),m//2)
        reject_inefficient_entries(soldict)
        self.assertTrue(soldict)
        # Direct solver-free families are generated on demand.  A selector
        # fallback here would have dozens or hundreds of auxiliaries.
        self.assertFalse([key for key,entry in soldict.items() if len(entry[7])>3])
        self.assertFalse([key for key,entry in soldict.items()
                          if not key[2] and key[1]==1 and entry[7]])
        self.assertFalse([
            key for key in soldict if not is_prime_power_modulus(key[0])
        ])

    def test_cache_is_versioned_json_not_executable_python(self):
        payload = json.loads(DEFAULT_MODULAR_CACHE.read_text(encoding="utf-8"))
        self.assertEqual(
            payload["format"], "cryptoqubo.fixed-modular-qubo-cache"
        )
        self.assertEqual(payload["version"], 1)
        self.assertEqual(len(payload["entries"]), len(soldict))
        self.assertFalse(Path("qubo_mod_n_eq_k.py").exists())

    def test_compact_text_inventory_matches_json(self):
        self.assertTrue(DEFAULT_MODULAR_SUMMARY.exists())
        summary = DEFAULT_MODULAR_SUMMARY.read_text(encoding="utf-8")
        self.assertEqual(summary, modular_cache_summary(soldict))
        self.assertIn(
            "n=43 k=1 L=(1,1,2,3,5,10,21) R=L "
            "vars=14 aux=0 max|Q|=16",
            summary,
        )
        # A verified signed-radix rechart replaced the old128 gauge. The
        # inventory must match the current JSON, not freeze its old weights.
        unit128_line=next(line for line in summary.splitlines() if line.startswith("n=128 k=1 "))
        self.assertIn("vars=15 aux=0 max|Q|=2",unit128_line)
        self.assertIn(
            "n=128 k=32 L=(1,2,4,8,16,32,64) R=L "
            "vars=14 aux=3 max|Q|=15",
            summary,
        )
        self.assertIn(
            "n=23 square X=(1,1,1,2,6,11) Y=(1,1,2,5,9)",
            summary,
        )
        self.assertIn(
            "n=23 k=1 L=(1,2,4,6,10) R=(1,2,4,8,8) "
            "vars=10 aux=0 max|Q|=4",
            summary,
        )

    def test_older_low_coefficient_basis_certificates_are_not_regressed(self):
        for modulus in (17, 19):
            with self.subTest(modulus=modulus):
                entry = soldict[modulus, 1, False]
                self.assertEqual(len(entry[7]), 0)
                self.assertEqual(max(map(abs, entry[6])), 2)

    def test_compact_dyadic_catalog_is_not_worse_than_solver_free_baselines(self):
        expected = {
            512: (22, 2),
            1024: (26, 2),
        }
        for modulus, (variable_count, max_coefficient) in expected.items():
            with self.subTest(modulus=modulus):
                entry = soldict[modulus, 1, False]
                compiler=(direct_power_of_two_wrapped_affine_unit_product_qubo
                          if modulus==1024 else direct_power_of_two_unit_product_qubo)
                problem, encoding = compiler(
                    modulus.bit_length() - 1
                )
                self.assertEqual(entry[0] + entry[1] + len(entry[7]), variable_count)
                self.assertEqual(len(entry[7]), 0)
                self.assertEqual(max(map(abs, entry[6])), max_coefficient)
                # New independently verified charts can improve the catalog
                # without changing the older solver-free construction itself.
                # Gauge and decoder equality are therefore not invariants.
                baseline = (
                    len(problem.left_basis), len(problem.right_basis),
                    problem.left_basis, problem.right_basis, (), (),
                    encoding.coefficients, (),
                )
                self.assertEqual(encoding.nsubs, 0)
                self.assertLessEqual(cache_entry_score(entry), cache_entry_score(baseline))

    def test_square_15_absorbs_its_auxiliary_into_the_input_radix(self):
        entry = derived_composite_entry(15, square=True)
        self.assertEqual(len(entry[7]), 0)
        self.assertEqual(entry[0] + len(entry[4]), 8)
        self.assertLessEqual(max(map(abs, entry[6])), 2)

    def test_cache_merge_is_variable_first(self):
        compact = (2, 2, (1, 2), (1, 2), (), (), [100, -80], [])
        coefficient_pretty_but_auxiliary = (
            2, 2, (1, 2), (1, 2), (), (), [1], [{(0, 0)}]
        )
        key = (5, 1, False)
        merged = merge_best_entries(
            {key: compact}, {key: coefficient_pretty_but_auxiliary}
        )
        self.assertEqual(merged[key], compact)
        self.assertLess(
            cache_entry_score(compact),
            cache_entry_score(coefficient_pretty_but_auxiliary),
        )

    def test_cache_merge_uses_coefficient_then_sparsity_tiebreaks(self):
        sparse = (
            2, 2, (1, 2), (1, 2), (), (), [5, 0, -5], []
        )
        dense_same_peak = (
            2, 2, (1, 2), (1, 2), (), (), [5, 1, -5], []
        )
        smaller_peak = (
            2, 2, (1, 2), (1, 2), (), (), [4, 4, 4], []
        )
        self.assertLess(
            cache_entry_score(smaller_peak), cache_entry_score(sparse)
        )
        self.assertLess(
            cache_entry_score(sparse), cache_entry_score(dense_same_peak)
        )

    def test_cache_merge_prefers_shared_product_radix_before_sparsity(self):
        symmetric = (
            2, 2, (1, 2), (2, 1), (), (), [2, 2, 2], []
        )
        asymmetric_sparse = (
            2, 2, (1, 2), (1, 3), (), (), [2, 0, 0], []
        )
        self.assertLess(
            cache_entry_score(symmetric),
            cache_entry_score(asymmetric_sparse),
        )

    def test_cache_merge_prefers_radix_state_to_auxiliary_at_equal_size(self):
        radix_state = (
            2, 3, (1, 2), (1, 1, 2), (), (), [1000, -900], []
        )
        auxiliary_state = (
            2, 2, (1, 2), (1, 2), (), (), [1], [{(0, 0, 0, 0)}]
        )
        self.assertEqual(
            cache_entry_score(radix_state)[0],
            cache_entry_score(auxiliary_state)[0],
        )
        self.assertLess(
            cache_entry_score(radix_state),
            cache_entry_score(auxiliary_state),
        )

    def test_rebuild_complete_zero_minterms_tracks_polished_zero_face(self):
        key = (49, 7, False)
        entry = soldict[key]
        deliberately_stale = (
            *entry[:5], tuple(entry[5][:1]), entry[6], entry[7]
        )
        repaired = rebuild_complete_zero_minterms({key: deliberately_stale})[key]
        self.assertGreater(len(repaired[5]), len(deliberately_stale[5]))
        self.assertEqual(len(repaired[5]), len(set(repaired[5])))

    def test_density_gate_counts_auxiliary_variables(self):
        # Modulus two has one bit of coverage, so the 3x threshold is three
        # total variables.  Three originals plus one auxiliary must fail.
        entry = (
            1, 2, (1,), (1, 1), (), (), [1], [{(0, 0, 0)}]
        )
        with self.assertRaisesRegex(ValueError, "total-variable density"):
            reject_inefficient_entries({(2, 1, False): entry})

    def test_solver_free_prime_zero_class_is_added_for_new_radix(self):
        unit = soldict[53, 1, False]
        zero = soldict[53, 0, False]
        self.assertEqual(zero[2:4], unit[2:4])
        self.assertEqual(zero[7], [])
        self.assertLessEqual(max(map(abs, zero[6])), 1)

    def test_successful_scanner_record_is_auto_importable(self):
        source = soldict[5, 1, False]
        imported = load_scan_certificates({
            "modulus": 5,
            "target": 1,
            "records": [{
                "left_basis": source[2],
                "right_basis": source[3],
                "auxiliary_bits": 0,
                "coefficients": source[6],
            }],
        })
        self.assertIn((5, 1, False), imported)
        self.assertEqual(imported[5, 1, False][7], [])

    def test_successful_standalone_search_is_auto_importable(self):
        source = soldict[5, 1, False]
        imported = load_fixed_search_certificate({
            "status": "sat",
            "modulus": 5,
            "target": 1,
            "left_basis": source[2],
            "right_basis": source[3],
            "auxiliary_bits": 0,
            "coefficients": source[6],
        })
        self.assertIn((5, 1, False), imported)
        self.assertEqual(imported[5, 1, False][7], [])

    def test_composite_import_requires_only_relation_compatible_coverage(self):
        # This compact unit-class radix omits nonunits 5 and 12 modulo 15.
        # They cannot occur in xy=1, so exhaustive semantic verification—not
        # prime-style coverage of every residue—is the correct import gate.
        source = derived_composite_entry(15)
        imported = load_fixed_search_certificate({
            "status": "sat",
            "modulus": 15,
            "target": 1,
            "left_basis": source[2],
            "right_basis": source[3],
            "auxiliary_bits": 0,
            "coefficients": source[6],
        })
        self.assertIn((15, 1, False), imported)

    def test_successful_square_scanner_record_is_auto_importable(self):
        source = soldict[5, -1, True]
        imported = load_square_scan_certificates({
            "relation": "square",
            "modulus": 5,
            "records": [{
                "input_basis": source[2],
                "output_basis": source[4],
                "auxiliary_bits": 0,
                "coefficients": source[6],
            }],
        })
        self.assertIn((5, -1, True), imported)
        self.assertEqual(imported[5, -1, True][7], [])

    def test_auxiliary_square_scanner_record_is_auto_importable(self):
        source = derived_composite_entry(15, square=True)
        imported = load_square_scan_certificates({
            "relation": "square",
            "modulus": 15,
            "records": [{
                "input_basis": source[2],
                "output_basis": source[4],
                "auxiliary_bits": len(source[7]),
                "coefficients": source[6],
            }],
        })
        self.assertIn((15, -1, True), imported)
        self.assertEqual(
            len(imported[15, -1, True][7]), len(source[7])
        )

    def test_standalone_polished_square_is_auto_importable(self):
        source = derived_composite_entry(15, square=True)
        imported = load_fixed_square_search_certificate({
            "status": "sat",
            "mode": "square",
            "modulus": 15,
            "left_basis": source[2],
            "right_basis": source[4],
            "auxiliary_bits": len(source[7]),
            "coefficients": source[6],
        })
        self.assertIn((15, -1, True), imported)
        self.assertEqual(
            len(imported[15, -1, True][7]), len(source[7])
        )

    def test_recovered_compact_baseline_is_preserved_or_improved(self):
        baseline = load_modular_cache(
            Path(
                "research_results/fixed_modular_qubo"
                "/legacy_modular_qubo_cache.json"
            )
        )
        for key, entry in baseline.items():
            if not is_prime_power_modulus(key[0]):
                continue
            with self.subTest(key=key):
                self.assertIn(key, soldict)
                self.assertLessEqual(
                    cache_entry_score(soldict[key]),
                    cache_entry_score(entry),
                )

    def test_exact_imported_certificates_are_present(self):
        expected = {
            (43, 1, False): (
                (1, 1, 2, 3, 5, 10, 21),
                (1, 1, 2, 3, 5, 10, 21),
                0,
            ),
            (47, 1, False): (
                (1, 1, 1, 3, 6, 12, 23),
                (1, 1, 1, 3, 6, 12, 23),
                0,
            ),
            (49, 1, False): (
                (1, 1, 2, 4, 8, 16, 17),
                (1, 1, 2, 4, 8, 16, 17),
                0,
            ),
            (49, 7, False): (
                (1, 1, 2, 3, 7, 14, 21),
                (1, 1, 2, 3, 7, 14, 21),
                0,
            ),
            (53, 1, False): (
                (1, 1, 1, 2, 4, 8, 16, 20),
                (1, 1, 1, 2, 4, 8, 16, 20),
                0,
            ),
            (256, 1, False): (
                (163, 86, 204, 200, 240, 224, 192, 128, 64, 128),
                (11, 254, 4, 248, 16, 32, 64, 128),
                0,
            ),
            (128, 32, False): (
                (1, 2, 4, 8, 16, 32, 64),
                (1, 2, 4, 8, 16, 32, 64),
                3,
            ),
            (81, 27, False): (
                (1, 2, 3, 6, 9, 18, 27, 54),
                (1, 2, 3, 6, 9, 18, 27, 54),
                0,
            ),
            (64, 4, False): (
                (1, 1, 1, 1, 2, 2, 8, 16, 32),
                (1, 1, 1, 1, 2, 2, 8, 16, 32),
                0,
            ),
            (64, 8, False): (
                (1, 1, 3, 3, 8, 16, 32),
                (1, 1, 3, 3, 8, 16, 32),
                0,
            ),
            (64, 16, False): (
                (1, 1, 2, 4, 8, 16, 32),
                (1, 1, 2, 4, 8, 16, 32),
                0,
            ),
            (81, 1, False): (
                (80, 1, 78, 3, 72, 9, 54, 27),
                (80, 1, 78, 3, 72, 9, 54, 27),
                0,
            ),
        }
        for key, (left, right, auxiliaries) in expected.items():
            with self.subTest(key=key):
                entry = soldict[key]
                self.assertEqual(left, entry[2])
                self.assertEqual(right, entry[3])
                self.assertEqual(auxiliaries, len(entry[7]))
        unit_128=soldict[128,1,False]
        self.assertEqual(unit_128[0]+unit_128[1],15)
        self.assertEqual(unit_128[7],[])
        self.assertEqual(max(map(abs,unit_128[6])),2)
        self.assertEqual(len(unit_128[5]),64)
        # The finite31-variable2048 constructor now meets the unchanged
        # density limit. The archived36-variable4096 cell also fits;its
        # primary successor uses35. Neither proves an all-width family.
        unit_2048 = soldict[2048, 1, False]
        self.assertEqual(unit_2048[0] + unit_2048[1], 31)
        self.assertEqual(unit_2048[7], [])
        self.assertEqual(max(map(abs, unit_2048[6])), 3)
        self.assertEqual(len(unit_2048[5]), 1024)
        unit_4096=soldict[4096,1,False]
        self.assertLessEqual(cache_entry_score(unit_4096)[:3],(35,0,7))
        self.assertEqual(unit_4096[7],[])
        self.assertEqual(len(unit_4096[5]),2048)

    def test_imported_prime_mterms_are_the_complete_raw_zero_sets(self):
        for key in (
            (43, 1, False),
            (47, 1, False),
            (49, 1, False),
            (49, 7, False),
            (53, 1, False),
            (64, 4, False),
            (64, 8, False),
            (64, 16, False),
            (81, 1, False),
        ):
            entry = soldict[key]
            left_bits, right_bits, _, _, _, mterms, coefficients, subterms = entry
            self.assertFalse(subterms)
            cached = {(left, right) for left, right, _ in mterms}
            actual = set()
            for original in itertools.product(
                (0, 1), repeat=left_bits + right_bits
            ):
                if qubo_energy(coefficients, original, ()) == 0:
                    left = sum(
                        bit << index
                        for index, bit in enumerate(original[:left_bits])
                    )
                    right = sum(
                        bit << index
                        for index, bit in enumerate(original[left_bits:])
                    )
                    actual.add((left, right))
            with self.subTest(key=key):
                self.assertEqual(actual, cached)

    def test_solver_free_large_classes_are_cached_or_generated(self):
        class_32 = get_qubo_ilp_mul_mod_n_eq_k(
            128, 32, square=False
        )
        self.assertEqual(class_32[2], (1, 2, 4, 8, 16, 32, 64))
        self.assertEqual(class_32[3], class_32[2])
        self.assertEqual(len(class_32[7]), 3)
        self.assertLessEqual(max(map(abs, class_32[6])), 15)

        self.assertIn((128, 64, False), soldict)
        entry = get_qubo_ilp_mul_mod_n_eq_k(128, 64, square=False)
        self.assertEqual(entry[2], (1, 2, 4, 8, 16, 32, 64))
        self.assertEqual(entry[3], entry[2])
        self.assertEqual(entry[7], [])
        self.assertLessEqual(max(map(abs, entry[6])), 2)

        self.assertTrue(all(
            entry[0] + entry[1] + len(entry[4]) + len(entry[7])
            <= (
                MAX_TOTAL_VARIABLES_PER_MODULUS_BIT
                * (modulus - 1).bit_length()
            )
            or admitted_finite_frontier_entry((modulus, _target, _square), entry)
            for (modulus, _target, _square), entry in soldict.items()
        ))

        unit_256 = get_qubo_ilp_mul_mod_n_eq_k(256, 1, square=False)
        self.assertEqual(len(unit_256[7]), 0)
        self.assertEqual(unit_256[0] + unit_256[1], 18)
        self.assertLessEqual(max(map(abs, unit_256[6])), 3)
        expected_large = {
            512: (22, 2),
            1024: (26, 2),
            2048: (31, 3),
            4096: (35, 7),
            # Variable-first frontier: the earlier41/Q10 remains a
            # coefficient alternative, not the primary variable optimum.
            8192: (39, 26),
            16384: (47, 19),
            32768: (57, 22),
        }
        for modulus, (variable_count, max_coefficient) in expected_large.items():
            with self.subTest(modulus=modulus):
                unit = get_qubo_ilp_mul_mod_n_eq_k(
                    modulus, 1, square=False
                )
                self.assertEqual(unit[7], [])
                # These are proved quality upper bounds,not immutable
                # optima. Allow later variable-first catalog improvements.
                self.assertLessEqual((unit[0]+unit[1],max(map(abs,unit[6]))),
                                     (variable_count,max_coefficient))

    def test_every_cache_entry_covers_its_modular_relation(self):
        for (modulus, value, square), entry in soldict.items():
            _, _, first, second, result, mterms, _, _ = entry
            with self.subTest(modulus=modulus, value=value, square=square):
                if square:
                    covered = {
                        (
                            self.decode(praw, first) % modulus,
                            self.decode(praw, first) % modulus,
                            self.decode(rraw, result) % modulus,
                        )
                        for praw, _, rraw in mterms
                    }
                    expected = {
                        (operand, operand, operand * operand % modulus)
                        for operand in range(modulus)
                    }
                else:
                    covered = {
                        (
                            self.decode(praw, first) % modulus,
                            self.decode(qraw, second) % modulus,
                            value,
                        )
                        for praw, qraw, _ in mterms
                    }
                    if math.gcd(value, modulus) == 1:
                        # The frontier8192 leaf has4096 unit pairs, not
                        # 8192**2 candidate pairs. Avoid quadratic test work.
                        expected = {
                            (left, value * pow(left, -1, modulus) % modulus, value)
                            for left in range(modulus)
                            if math.gcd(left, modulus) == 1
                        }
                    else:
                        expected = {
                            (left, right, value)
                            for left in range(modulus)
                            for right in range(modulus)
                            if left * right % modulus == value
                        }
                self.assertEqual(expected, covered)

    def test_regeneration_is_deterministic_and_selector_free(self):
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory) / "qubo_mod_n_eq_k.json"
            regenerated = regenerate(target)
            self.assertEqual(soldict, regenerated)
            self.assertEqual(
                target.read_bytes(), DEFAULT_MODULAR_CACHE.read_bytes()
            )
            self.assertEqual(
                target.with_suffix(".txt").read_bytes(),
                DEFAULT_MODULAR_SUMMARY.read_bytes(),
            )

    def test_recent_compact_source_entries_match_the_cache(self):
        generated = compact_entries(
            Path("research_results/fixed_modular_qubo"),
            modified_after=DEFAULT_MODULAR_CACHE.stat().st_mtime,
        )
        for key, entry in generated.items():
            if not is_prime_power_modulus(key[0]):
                continue
            with self.subTest(key=key):
                self.assertIn(key, soldict)
                self.assertLessEqual(
                    cache_entry_score(soldict[key]),
                    cache_entry_score(entry),
                )


if __name__ == "__main__":
    unittest.main()

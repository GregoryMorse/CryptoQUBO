import unittest

from sat_qubo.aes_qubo import (
    _simplify_xor_system_pass,
    _xor_system_weight,
    simplify_xor_system,
)
from sat_qubo.cnf_tools import MULTIXNOR, MULTIXOR
from sat_qubo.xor_basis import row_variable_bqm as integrated_row_variable_bqm
from scripts.xor_basis_search import (
    _xor_row_bqm_via_nf,
    merge_bqm,
    optimize_reduced_xor_system,
    quadratic_delta,
    xor_auxiliary_quadratic_terms,
    xor_row_bqm,
    xor_row_variable_bqm,
)


def xor_relation(output, *inputs, inverted=False):
    marker = MULTIXNOR if inverted else MULTIXOR
    return ((output,), (marker, ((), frozenset(inputs))))


def rowspace_signature(system):
    relations = [
        relation
        for relation in system
        if len(relation) == 2
        and relation[1][0] in (MULTIXOR, MULTIXNOR)
    ]
    variables = sorted(
        {
            variable
            for outputs, (_marker, (_formulae, inputs)) in relations
            for variable in (*outputs, *inputs)
        }
    )
    positions = {variable: index for index, variable in enumerate(variables)}
    coefficient_mask = (1 << len(variables)) - 1
    basis = {}

    for outputs, (marker, (_formulae, inputs)) in relations:
        variables_in_row = set(inputs)
        variables_in_row.symmetric_difference_update(outputs)
        row = sum(1 << positions[variable] for variable in variables_in_row)
        row |= int(marker == MULTIXNOR) << len(variables)

        while row & coefficient_mask:
            pivot_bit = (row & coefficient_mask) & -(row & coefficient_mask)
            pivot = pivot_bit.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
        else:
            if row:
                raise AssertionError("inconsistent XOR system")

    for pivot in sorted(basis, reverse=True):
        pivot_bit = 1 << pivot
        for earlier_pivot in basis:
            if earlier_pivot < pivot and basis[earlier_pivot] & pivot_bit:
                basis[earlier_pivot] ^= basis[pivot]
    return tuple(sorted(basis.values()))


class SimplifyXorSystemTests(unittest.TestCase):
    def test_integrated_row_objective_matches_direct_xor_terms(self):
        labels = list(range(20))
        for width in range(2, 18):
            row = (1 << width) - 1
            for parity in (False, True):
                for preferred_output in (0, width - 1, width + 1):
                    with self.subTest(
                        width=width,
                        parity=parity,
                        preferred_output=preferred_output,
                    ):
                        self.assertEqual(
                            integrated_row_variable_bqm(
                                row,
                                parity,
                                preferred_output,
                                labels,
                            ),
                            xor_row_variable_bqm(
                                row,
                                parity,
                                preferred_output,
                                labels,
                            ),
                        )

    def test_iterates_until_sparse_row_weight_stops_improving(self):
        system = [
            xor_relation("x0", "p0", "p1", "p3", "p4"),
            xor_relation("x1", "p0", "p1", "p4", "x0"),
            xor_relation("x2", "p3", "x0"),
            xor_relation("x3", "p0", "p1", "x0"),
        ]

        one_pass = _simplify_xor_system_pass(system)
        reduced = simplify_xor_system(system, optimize=False)

        self.assertEqual(_xor_system_weight(system), 17)
        self.assertEqual(_xor_system_weight(one_pass), 13)
        self.assertEqual(_xor_system_weight(reduced), 12)
        self.assertEqual(
            _xor_system_weight(_simplify_xor_system_pass(reduced)),
            _xor_system_weight(reduced),
        )

    def test_preserves_the_affine_gf2_row_space(self):
        system = [
            xor_relation("x0", "p0", "p1", "p3", "p4"),
            xor_relation("x1", "p0", "p1", "p4", "x0", inverted=True),
            xor_relation("x2", "p3", "x0"),
            xor_relation("x3", "p0", "p1", "x0", inverted=True),
        ]

        self.assertEqual(
            rowspace_signature(
                simplify_xor_system(system, iterations=1_000, seed=7)
            ),
            rowspace_signature(system),
        )

    def test_empty_system_is_returned_unchanged(self):
        system = []
        self.assertIs(simplify_xor_system(system), system)

    def test_annealing_moves_preserve_the_affine_row_space(self):
        system = [
            xor_relation("x0", "p0", "p1", "p3", "p4"),
            xor_relation("x1", "p0", "p1", "p4", "x0"),
            xor_relation("x2", "p3", "x0"),
            xor_relation("x3", "p0", "p1", "x0"),
        ]

        result = optimize_reduced_xor_system(
            simplify_xor_system(system),
            iterations=1_000,
            seeds=[7],
            candidates=4,
        )

        self.assertEqual(
            rowspace_signature(result.submap),
            rowspace_signature(system),
        )

    def test_incremental_quadratic_count_matches_full_remerge(self):
        old = xor_row_bqm(0b1111, False, 0, 0)
        other = xor_row_bqm(0b1101, True, 2, 1)
        replacement = xor_row_bqm(0b1011, True, 0, 0)
        cancelled_key, cancelled_coefficient = next(iter(old.items()))
        background = {cancelled_key: -cancelled_coefficient}

        aggregate = background.copy()
        merge_bqm(aggregate, old)
        merge_bqm(aggregate, other)
        before = len(aggregate)
        predicted_delta = quadratic_delta(aggregate, old, replacement)

        merge_bqm(aggregate, old, -1)
        merge_bqm(aggregate, replacement)

        rebuilt = background.copy()
        merge_bqm(rebuilt, replacement)
        merge_bqm(rebuilt, other)
        self.assertEqual(aggregate, rebuilt)
        self.assertEqual(len(aggregate) - before, predicted_delta)
        self.assertTrue(all(aggregate.values()))

    def test_direct_xor_bqm_matches_general_nf_constructor(self):
        for width in range(1, 18):
            row = (1 << width) - 1
            for parity in (False, True):
                for preferred_output in (0, width - 1, width + 2):
                    with self.subTest(
                        width=width,
                        parity=parity,
                        preferred_output=preferred_output,
                    ):
                        arguments = (
                            row,
                            parity,
                            preferred_output,
                            width,
                        )
                        self.assertEqual(
                            xor_row_bqm(*arguments),
                            _xor_row_bqm_via_nf(*arguments),
                        )
                        self.assertEqual(
                            len(xor_row_bqm(*arguments)),
                            len(
                                xor_row_variable_bqm(
                                    row,
                                    parity,
                                    preferred_output,
                                )
                            )
                            + xor_auxiliary_quadratic_terms(width),
                        )


if __name__ == "__main__":
    unittest.main()

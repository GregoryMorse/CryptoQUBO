import unittest

import logic_crypto  # noqa: F401 - wires the legacy module globals together
from compiler.gf2_circuit_qubo import aes_sbox_permutation
from sat_qubo.aes_qubo import (
    AES_SBOX_OUTPUT_BASIS,
    aes_inverse_s_box_compiler,
    aes_inverse_s_box_frobenius,
    aes_s_box_compiler,
    aes_s_box_direct,
    aes_s_box_frobenius,
    aes_s_box_xag,
    aes_s_box_output_basis,
    aes_inverse_s_box_xag,
)
from sat_qubo.cnf_tools import (
    AFFINEOUTPUTBASIS,
    QUBOLOGICMARKER,
    bits_to_integer,
    integer_to_bits,
    var_to_bits,
    wff_submap_to_sol,
    wff_outputs_to_cnf_unconstrained,
)
from sat_qubo.ksat_qubo import (
    expand_affine_output_bases,
    max_ksat_to_qubo,
    qubo_submap_to_sol,
)
from sat_qubo.xor_basis import xor_auxiliaries


class AesSboxOutputBasisTests(unittest.TestCase):
    def test_direct_and_basis_sboxes_match_all_256_values(self):
        expected = aes_sbox_permutation()
        direct = tuple(
            bits_to_integer(aes_s_box_direct(integer_to_bits(value, 8)))
            for value in range(256)
        )
        basis = tuple(
            bits_to_integer(
                aes_s_box_output_basis(integer_to_bits(value, 8))
            )
            for value in range(256)
        )
        self.assertEqual(direct, expected)
        self.assertEqual(basis, expected)

    def test_compiler_forward_and_inverse_sboxes_match_all_256_values(self):
        expected = aes_sbox_permutation()
        inverse = [0] * 256
        for source, target in enumerate(expected):
            inverse[target] = source
        forward = tuple(
            bits_to_integer(aes_s_box_compiler(integer_to_bits(value, 8)))
            for value in range(256)
        )
        backward = tuple(
            bits_to_integer(
                aes_inverse_s_box_compiler(integer_to_bits(value, 8))
            )
            for value in range(256)
        )
        self.assertEqual(forward, expected)
        self.assertEqual(backward, tuple(inverse))

    def test_all_frobenius_bases_match_forward_and_inverse_sboxes(self):
        expected = aes_sbox_permutation()
        inverse = [0] * 256
        for source, target in enumerate(expected):
            inverse[target] = source
        for power in range(8):
            forward = tuple(
                bits_to_integer(
                    aes_s_box_frobenius(integer_to_bits(value, 8), power)
                )
                for value in range(256)
            )
            backward = tuple(
                bits_to_integer(
                    aes_inverse_s_box_frobenius(
                        integer_to_bits(value, 8), power
                    )
                )
                for value in range(256)
            )
            self.assertEqual(forward, expected)
            self.assertEqual(backward, tuple(inverse))

    def test_compiler_markers_lift_all_forward_and_inverse_traces_to_zero(self):
        expected = aes_sbox_permutation()
        inverse = [0] * 256
        for source, target in enumerate(expected):
            inverse[target] = source
        for operation, permutation in (
            (aes_s_box_compiler, expected),
            (aes_inverse_s_box_compiler, inverse),
        ):
            inputs = var_to_bits("input_", 8)
            outputs = operation(inputs)
            cnf, varmap, submap, formmaps, result = (
                wff_outputs_to_cnf_unconstrained(outputs)
            )
            markers = [
                relation for relation in submap
                if relation[1][0] == QUBOLOGICMARKER
            ]
            self.assertEqual(len(markers), 1)
            bqm, constant, _qubo_varmap, qubo_submap = max_ksat_to_qubo(
                cnf,
                {varmap[symbol]: symbol for symbol in varmap},
                False,
                formmaps,
                markers,
                xor_iterations=0,
            )
            self.assertEqual(
                len({variable for pair in bqm for variable in pair}), 101
            )
            for value in range(256):
                solution = {
                    expression[0]: bit
                    for expression, bit in zip(
                        inputs, integer_to_bits(value, 8)
                    )
                }
                solution = wff_submap_to_sol(solution, submap)
                solution = qubo_submap_to_sol(solution, qubo_submap)
                actual = bits_to_integer(
                    [solution[expression[0]] for expression in result]
                )
                energy = constant + sum(
                    coefficient
                    * int(solution[first])
                    * int(solution[second])
                    for (first, second), coefficient in bqm.items()
                )
                self.assertEqual(actual, permutation[value])
                self.assertEqual(energy, 0)

    def test_xag_marker_is_exact_in_both_directions(self):
        expected = aes_sbox_permutation()
        inverse = [0] * 256
        for source, target in enumerate(expected):
            inverse[target] = source
        for operation, permutation in (
            (aes_s_box_xag, expected),
            (aes_inverse_s_box_xag, inverse),
        ):
            actual = tuple(
                bits_to_integer(operation(integer_to_bits(value, 8)))
                for value in range(256)
            )
            self.assertEqual(actual, tuple(permutation))

    def test_tagged_basis_has_full_rank_and_thirteen_quotient_bits(self):
        outputs = aes_s_box_output_basis(var_to_bits("input_", 8))
        _cnf, _varmap, submap, _formmaps, _result = (
            wff_outputs_to_cnf_unconstrained(outputs)
        )
        tagged = [
            relation
            for relation in submap
            if len(relation[1]) == 2
            and relation[1][0] == AFFINEOUTPUTBASIS
        ]
        self.assertEqual(len(tagged), 1)
        expanded = expand_affine_output_bases(tagged)
        self.assertEqual(len(expanded), 8)
        self.assertEqual(
            sum(
                xor_auxiliaries(len(relation[1][1][1]) + 1)
                for relation in expanded
            ),
            13,
        )
        self.assertEqual(len(AES_SBOX_OUTPUT_BASIS), 8)

    def test_unit_only_cnf_does_not_require_ternary_library(self):
        bqm, const, _varmap, _submap = max_ksat_to_qubo(
            {frozenset((1,))},
            {1: "x"},
            xor_iterations=0,
        )
        self.assertEqual(const, 1)
        self.assertEqual(bqm, {("x", "x"): -1})


if __name__ == "__main__":
    unittest.main()

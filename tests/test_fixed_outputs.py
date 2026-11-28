import itertools
import unittest

from sat_qubo.cnf_tools import (
    MULTIAND,
    check_sat,
    var_to_bits,
    wff_outputs_to_cnf,
    wff_outputs_to_cnf_unconstrained,
    wff_submap_to_sol,
)


class FixedOutputTests(unittest.TestCase):
    def test_direct_output_literals_preserve_semantics_without_wrapper(self):
        outputs = var_to_bits("v", 3)
        cnf, varmap, submap, _formmaps = wff_outputs_to_cnf(
            outputs,
            (True, False, True),
        )

        self.assertFalse(
            any(
                len(definition) == 2 and definition[0] == MULTIAND
                for _output, definition in submap
            )
        )
        for values in itertools.product((False, True), repeat=3):
            solmap = {
                output[0]: value
                for output, value in zip(outputs, values)
            }
            solmap = wff_submap_to_sol(solmap, submap)
            literals = {
                varmap[symbol] if value else -varmap[symbol]
                for symbol, value in solmap.items()
                if symbol in varmap
            }
            self.assertEqual(
                check_sat(cnf, literals),
                values == (True, False, True),
            )

    def test_rejects_mismatched_output_lengths(self):
        outputs = var_to_bits("v", 2)
        with self.assertRaises(ValueError):
            wff_outputs_to_cnf(outputs, (True,))

    def test_symbolic_outputs_do_not_add_an_equality_layer(self):
        outputs = var_to_bits("v", 3)
        cnf, _varmap, submap, _formmaps, result_bits = (
            wff_outputs_to_cnf_unconstrained(outputs)
        )

        self.assertEqual(cnf, [])
        self.assertEqual(result_bits, tuple(outputs))
        self.assertEqual(submap, [])


if __name__ == "__main__":
    unittest.main()

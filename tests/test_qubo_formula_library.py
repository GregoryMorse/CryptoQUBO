import importlib
import itertools
import unittest

from sat_qubo.cnf_tools import MODINV_GF2_4
from sat_qubo.qubo_encoding import get_nary_func, ilp_to_bqm


aes_qubo_module = importlib.import_module("sat_qubo.aes_qubo")
ksat_qubo_module = importlib.import_module("sat_qubo.ksat_qubo")


class QuboFormulaLibraryTests(unittest.TestCase):
    def test_modinv_gf2_4_is_an_ideal_nonnegative_encoding(self):
        coeffs, subfuncs = ksat_qubo_module.qubo_formula_lib[MODINV_GF2_4]
        variables = tuple(f"x{i}" for i in range(8))
        bqm, constant, submap, next_index = ilp_to_bqm(
            {}, 0, {}, 0, variables, coeffs, subfuncs
        )

        self.assertEqual(next_index, 1)
        self.assertEqual(tuple(submap), ("a0",))
        self.assertEqual(max(map(abs, coeffs)), 38)

        for bits in itertools.product((0, 1), repeat=8):
            valid = all(
                bits[4 + output]
                == int(
                    aes_qubo_module.modinv_gf2_4_funcs(
                        output, *bits[:4]
                    )
                )
                for output in range(4)
            )
            energies = []
            for auxiliary in (0, 1):
                assignment = dict(zip(variables, bits))
                assignment["a0"] = auxiliary
                energies.append(
                    constant
                    + sum(
                        coefficient * assignment[left] * assignment[right]
                        for (left, right), coefficient in bqm.items()
                    )
                )

            expected_auxiliary = get_nary_func(subfuncs[0], 8)(*bits)
            self.assertGreaterEqual(min(energies), 0)
            if valid:
                self.assertEqual(min(energies), 0)
                self.assertEqual(energies[expected_auxiliary], 0)
            else:
                self.assertGreaterEqual(min(energies), 1)


if __name__ == "__main__":
    unittest.main()

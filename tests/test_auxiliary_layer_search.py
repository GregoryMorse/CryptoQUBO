import itertools
import unittest

from sat_qubo.modular_qubo import qubo_energy
from scripts.search_fixed_codebook_one_aux import (
    assemble_one_auxiliary,
)
from scripts.search_fixed_codebook_two_aux import assemble


class AuxiliaryLayerCoefficientTests(unittest.TestCase):
    def test_one_auxiliary_uses_catalog_coefficient_order(self):
        q0 = (2, -3, 5, 7)
        affine = (11, -13, 17)
        coefficients = assemble_one_auxiliary(q0, affine, 2)
        for original in itertools.product((0, 1), repeat=2):
            base = qubo_energy(q0, original, ())
            correction = (
                affine[0] * original[0]
                + affine[1] * original[1]
                + affine[2]
            )
            for auxiliary in ((0,), (1,)):
                self.assertEqual(
                    qubo_energy(coefficients, original, auxiliary),
                    base + auxiliary[0] * correction,
                )

    def test_two_auxiliary_layers_use_catalog_coefficient_order(self):
        q0 = (2, -3, 5, 7)
        first = (11, -13, 17)
        second = (19, -23, 29)
        cross = 31
        coefficients = assemble(q0, first, second, cross, 2)
        for original in itertools.product((0, 1), repeat=2):
            base = qubo_energy(q0, original, ())
            first_value = (
                first[0] * original[0]
                + first[1] * original[1]
                + first[2]
            )
            second_value = (
                second[0] * original[0]
                + second[1] * original[1]
                + second[2]
            )
            for auxiliary in itertools.product((0, 1), repeat=2):
                expected = (
                    base
                    + auxiliary[0] * first_value
                    + auxiliary[1] * second_value
                    + auxiliary[0] * auxiliary[1] * cross
                )
                self.assertEqual(
                    qubo_energy(coefficients, original, auxiliary),
                    expected,
                )


if __name__ == "__main__":
    unittest.main()

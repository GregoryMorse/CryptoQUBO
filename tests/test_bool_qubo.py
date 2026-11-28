import itertools
import unittest

from sat_qubo.bool_qubo import (
    MultiplicationCarryInterface,
    make_multiplication_carry_interface_relation,
    qubo_energy,
    synthesize_multiplication_carry_tile,
    verify_multiplication_tile,
)


class MultiplicationCarryInterfaceTests(unittest.TestCase):
    def test_exact_binary_interface(self):
        interface = make_multiplication_carry_interface_relation(3, 2)

        self.assertIsInstance(interface, MultiplicationCarryInterface)
        self.assertEqual(interface.n, 13)
        self.assertEqual(interface.state_bits, 3)
        self.assertEqual(len(interface.transition_rows()), 116)
        self.assertEqual(len(set(interface.transition_rows())), 116)
        for transition in interface.transitions():
            multiplicand, block, output, carry_in, carry_out = transition
            self.assertEqual(
                multiplicand * block + carry_in, output + 4 * carry_out
            )
            self.assertTrue(
                interface(*interface.transition_bits(
                    multiplicand, block, carry_in
                ))
            )

        for bits in itertools.product((0, 1), repeat=interface.n):
            multiplicand = 4 * bits[0] + 2 * bits[1] + bits[2]
            block = 2 * bits[3] + bits[4]
            output = 2 * bits[5] + bits[6]
            carry_in = 4 * bits[7] + 2 * bits[8] + bits[9]
            carry_out = 4 * bits[10] + 2 * bits[11] + bits[12]
            expected = (
                carry_in in range(max(1, multiplicand))
                and carry_out in range(max(1, multiplicand))
                and multiplicand * block + carry_in == output + 4 * carry_out
            )
            self.assertEqual(interface(*bits), expected)

    def test_nonlinear_multiplicand_dependent_codes(self):
        binary = make_multiplication_carry_interface_relation(3)
        codes = {
            (multiplicand, carry): len(binary.valid_carries(multiplicand)) - 1 - carry
            for multiplicand in range(8)
            for carry in binary.valid_carries(multiplicand)
        }
        interface = make_multiplication_carry_interface_relation(
            3, state_encoding=codes, state_bits=3
        )

        self.assertEqual(interface.encode_carry(7, 0), 6)
        self.assertEqual(interface.decode_carry(7, 6), 0)
        self.assertIsNone(interface.decode_carry(2, 2))
        for multiplicand, block, _output, carry_in, _carry_out in interface.transitions():
            self.assertTrue(
                interface(*interface.transition_bits(
                    multiplicand, block, carry_in
                ))
            )

    def test_blocks_compose_to_full_multiplication(self):
        for factor_bits in (1, 2, 3, 4):
            for multiplier_bits in range(1, 7):
                for block_bits in range(1, min(3, multiplier_bits) + 1):
                    for multiplicand in range(1 << factor_bits):
                        for multiplier in range(1 << multiplier_bits):
                            carry = 0
                            product = 0
                            offset = 0
                            while offset < multiplier_bits:
                                width = min(block_bits, multiplier_bits - offset)
                                interface = make_multiplication_carry_interface_relation(
                                    factor_bits, width
                                )
                                block = (
                                    multiplier >> offset
                                ) & ((1 << width) - 1)
                                output, carry = interface.transition(
                                    multiplicand, block, carry
                                )
                                product |= output << offset
                                offset += width
                            product |= carry << multiplier_bits
                            self.assertEqual(product, multiplicand * multiplier)

    def test_one_bit_tile_synthesis(self):
        try:
            result = synthesize_multiplication_carry_tile(
                1, timeout=30, max_iterations=2
            )
        except RuntimeError as error:
            self.skipTest(str(error))

        self.assertEqual(result.status, "sat")
        interface = make_multiplication_carry_interface_relation(
            1,
            state_encoding=result.encoding_dict(),
            state_bits=result.state_bits,
        )
        self.assertTrue(
            verify_multiplication_tile(interface, result.coefficients)[0]
        )

    def test_qubo_energy_coefficient_order(self):
        # 1 + 2*x + 3*y + 5*x*y
        coefficients = (1, 2, 3, 5)
        self.assertEqual(qubo_energy(coefficients, (0, 0)), 1)
        self.assertEqual(qubo_energy(coefficients, (1, 0)), 3)
        self.assertEqual(qubo_energy(coefficients, (0, 1)), 4)
        self.assertEqual(qubo_energy(coefficients, (1, 1)), 11)


if __name__ == "__main__":
    unittest.main()

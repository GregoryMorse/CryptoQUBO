import unittest

from sat_qubo.hash_qubo import (
    md5,
    md5_cnf,
    sha1,
    sha1_cnf,
    sha256,
    sha256_cnf,
)
from sat_qubo.qubo_encoding import bits_to_integer, integer_to_bits


def padded_block(message, byteorder):
    return (
        message
        + b"\x80"
        + b"\0" * (55 - len(message))
        + (len(message) * 8).to_bytes(8, byteorder)
    )


def bits_to_bytes(bits):
    return bytes(
        bits_to_integer(bits[offset : offset + 8])
        for offset in range(0, len(bits), 8)
    )


class HashBlockSizeTests(unittest.TestCase):
    def test_block_sizes_one_and_six_preserve_hash_semantics(self):
        message = b"e=mc^2"
        cases = (
            (md5_cnf, md5, "little"),
            (sha1_cnf, sha1, "big"),
            (sha256_cnf, sha256, "big"),
        )
        for hash_cnf, oracle, byteorder in cases:
            block_bits = [
                bit
                for value in padded_block(message, byteorder)
                for bit in integer_to_bits(value, 8)
            ]
            expected = oracle(bytearray(message))
            for block_size in (1, 6):
                with self.subTest(hash=hash_cnf.__name__, block_size=block_size):
                    result = hash_cnf(
                        list(block_bits),
                        merkledamgard=False,
                        block_size=block_size,
                    )
                    self.assertEqual(bits_to_bytes(result).hex(), expected)

    def test_invalid_block_size_is_rejected(self):
        from sat_qubo.hash_qubo import multiadd

        with self.assertRaises(ValueError):
            multiadd([[False]], 1, block_size=0)


if __name__ == "__main__":
    unittest.main()

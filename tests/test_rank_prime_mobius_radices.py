import unittest

from scripts.rank_prime_mobius_radices import (
    inverse_mobius_support,
    minimum_and_closure,
    rank_prime_mobius_radices,
)


class PrimeMobiusRadixRankingTests(unittest.TestCase):
    def test_minimum_and_closure(self):
        self.assertEqual(minimum_and_closure(3, (0, 1, 2, 4)), (0, ()))
        count, masks = minimum_and_closure(3, (0b111,))
        self.assertEqual(count, 1)
        self.assertIn(masks[0], (0b011, 0b101, 0b110))
        self.assertEqual(
            minimum_and_closure(3, (0b011, 0b111)),
            (0, ()),
        )

    def test_exact_small_prime_ranking(self):
        result = rank_prime_mobius_radices(7, limit=2)
        self.assertEqual(result["bases_tested"], 2)
        self.assertEqual(result["radices"][0]["directions"], [1, 1, 3])
        support = inverse_mobius_support(7, (1, 1, 3))
        self.assertEqual(
            result["minimum_support_count"],
            len(support),
        )


if __name__ == "__main__":
    unittest.main()

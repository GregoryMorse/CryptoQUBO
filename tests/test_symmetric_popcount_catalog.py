import unittest

from scripts.generate_symmetric_popcount_catalog import build


class SymmetricPopcountCatalogTests(unittest.TestCase):
    def test_complete_five_six_input_counts(self):
        data = build((5, 6))
        self.assertEqual(len(data["entries"]), 64 + 128)
        self.assertEqual(data["counts"]["5"]["total"], 64)
        self.assertEqual(data["counts"]["6"]["total"], 128)
        self.assertTrue(all(entry["pareto"] for entry in data["entries"]))


if __name__ == "__main__":
    unittest.main()

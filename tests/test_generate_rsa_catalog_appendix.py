import json
import unittest
from pathlib import Path

from scripts.generate_rsa_catalog_appendix import generate, premium_entries


ROOT = Path(__file__).resolve().parents[1]


class RsaCatalogAppendixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = json.loads(
            (ROOT / "sat_qubo/data/qubo_mod_n_eq_k.json").read_text(
                encoding="utf-8"
            )
        )["entries"]

    def test_premium_filter_excludes_only_zero_products(self):
        entries = premium_entries(self.records)
        self.assertTrue(entries)
        self.assertFalse(
            any(
                entry["relation"] == "fixed_product"
                and entry["target"] == 0
                for entry in entries
            )
        )
        self.assertEqual(
            len(entries),
            sum(
                entry["relation"] == "square"
                or entry["target"] != 0
                for entry in self.records
            ),
        )

    def test_output_contains_radices_and_complete_vectors(self):
        output = generate(self.records)
        self.assertIn("product n=29 k=1; L=[1, 2, 4, 7, 15]", output)
        self.assertIn("square n=15; X=[1, 1, 3, 4, 5]", output)
        for entry in premium_entries(self.records):
            vector = "q=[" + ", ".join(map(str, entry["coefficients"])) + "]"
            self.assertIn(vector, output)


if __name__ == "__main__":
    unittest.main()

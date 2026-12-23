"""Tests for the aggregate-only Table 3A check."""
import csv
import io
import json
import runpy
import unittest
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
from statistics import mean, median, pvariance

ROOT = Path(__file__).resolve().parent
lib = runpy.run_path(str(ROOT / "check_table3a.py"))
text = (ROOT / "summaries/table3a.csv").read_text(encoding="utf-8-sig")
lineage = json.loads((ROOT / "aggregate/lineage.json").read_text(encoding="utf-8-sig"))


class TestTable(unittest.TestCase):
    def test_decimal_arithmetic(self):
        # Artificial examples independent of the archived measurements.
        for xs in [[0, 1], [123, 456, 789, 956], [700, 700, 700, 700], [1000, 999], [699, 700]]:
            scaled = [D(x) / 1000 for x in xs]
            n = len(xs)
            hits = sum(x >= 700 for x in xs)
            inp = n, sum(xs), sum(x*x for x in xs), int(median(xs)*2), hits
            got = lib["report"](inp)
            want = [n, mean(scaled).quantize(D("0.001"), rounding=ROUND_HALF_UP),
                    pvariance(scaled).sqrt().quantize(D("0.001"), rounding=ROUND_HALF_UP),
                    median(scaled), hits, n]
            self.assertEqual(got, want)

    def test_format(self):
        rows = lib["validate"](text, lineage)
        self.assertEqual(len(rows), 5)
        self.assertEqual(rows, lib["validate"](text.replace("\n", "\r\n"), lineage))

    def test_each_numeric_cell(self):
        for i in range(1, 6):
            for j in range(1, 6):
                grid = list(csv.reader(io.StringIO(text)))
                grid[i][j] = str(int(grid[i][j]) + 1)
                with self.subTest(row=i, col=j), self.assertRaises(ValueError):
                    lib["validate"]("\n".join(",".join(r) for r in grid), lineage)

    def test_wrong_membership(self):
        for field in ("n_monomer", "n_selected_monomer", "n_scored"):
            with self.assertRaises(ValueError):
                lib["validate"](text, {**lineage, field: 0})
        with self.assertRaises(ValueError):
            lib["validate"](text.replace("T3A-01", "T3A-02"), lineage)

    def test_incompatible_sums(self):
        for group in [(0, 0, 0, 0), (2, 1, 1, 2), (4, 100, 0, 0),
                      (2, 1000, 500001, 0), (1, 0, 1, 0), (2, 1399, 978601, 0)]:
            with self.assertRaises(ValueError):
                lib["check_totals"](*group)


if __name__ == "__main__":
    unittest.main()

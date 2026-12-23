"""Offline tests for grouped summaries. Only small artificial examples are used."""
import csv
import itertools
import runpy
import statistics
import tempfile
import unittest
from fractions import Fraction as Q
from pathlib import Path

m = runpy.run_path(str(Path(__file__).with_name("check_grouped.py")))
bounds, permitted = m["grouped_bounds"], m["permitted"]


def variance(xs):
    mean = Q(sum(xs), len(xs))
    return sum((x - mean) ** 2 for x in xs) / len(xs)


class Checks(unittest.TestCase):
    def test_single_bin(self):
        self.assertEqual(bounds([(6, 1)])["sd_pop"], (0, 0))
        self.assertEqual(bounds([(6, 2)])["sd_pop"], (0, 9))
        self.assertEqual(bounds([(6, 3)])["sd_pop"], (0, 8))

    def test_extrema(self):
        # Exhaustive vertex search for maxima and all breakpoints of a
        # piecewise quadratic with rational stationary points for minima.
        for counts in itertools.product(range(3), repeat=3):
            n = sum(counts)
            if not n:
                continue
            edges = [0, 1, 4, 8]
            boxes = [(edges[j], edges[j+1]) for j, count in enumerate(counts) for _ in range(count)]
            result = bounds(list(zip(edges[1:], itertools.accumulate(counts))))
            vertices = [tuple(sorted(xs)) for xs in itertools.product(*boxes)]
            centers = {Q(i, k) for k in range(1, n+1) for i in range(8*k + 1)}
            def loss(c):
                return sum(max(Q(0), a-c, c-b) ** 2 for a, b in boxes) / n
            self.assertEqual(result["sd_pop"], (min(map(loss, centers)), max(map(variance, vertices))))
            means = [Q(sum(xs), n) for xs in vertices]
            self.assertEqual(result["mean"], (min(means), max(means)))
            if n >= 2:
                quartiles = [statistics.quantiles(list(map(Q, xs)), method="inclusive") for xs in vertices]
                for j, name in enumerate(["q1", "median", "q3"]):
                    q = [row[j] for row in quartiles]
                    self.assertEqual(result[name], (min(q), max(q)))

    def test_rounding(self):
        self.assertTrue(permitted((Q(1, 8), Q(1, 8)), "0.13"))
        self.assertFalse(permitted((Q(1, 8), Q(1, 8)), "0.130"))
        self.assertTrue(permitted((Q(2), Q(2)), "1.414", True))
        self.assertFalse(permitted((Q(2), Q(2)), "1.415", True))
        for x in ("nan", "inf", "-1", "1.5e2", "", " 1"):
            with self.assertRaises(ValueError):
                permitted((0, 1), x)

    def test_bad_curve(self):
        for points in ([], [(5, 0)], [(1, -1)], [(2, 1), (2, 2)], [(2, 3), (3, 1)]):
            with self.assertRaises(ValueError):
                bounds(points)

    def test_summary_file(self):
        curves = {"example": (2, 2, bounds([(6, 2)]))}
        good = ["example", "2", "2", "3.00", "1.00", "2.50", "3.00", "3.50"]
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "example.csv"
            def run(rows):
                with path.open("w", encoding="utf-8", newline="") as f:
                    csv.writer(f).writerows([m["FIELDS"], *rows])
                return m["compare"](path, curves)
            self.assertEqual(run([good]), [])
            for j, field in enumerate(m["FIELDS"][1:], 1):
                edited = good.copy()
                edited[j] = "12"
                findings = run([edited])
                self.assertEqual(len(findings), 1)
                self.assertEqual(findings[0][1], field)
            for bad in [[], [good, good], [good[:-1]], [good+[""]]]:
                with self.assertRaises(ValueError):
                    run(bad)


if __name__ == "__main__":
    unittest.main()

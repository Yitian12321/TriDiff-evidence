"""Necessary checks on reported summaries using only public cumulative counts."""
import argparse
import csv
import runpy
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STATS = ("mean", "sd_pop", "q1", "median", "q3")
FIELDS = ("cohort", "N", "passes_at_10", *STATS)


def grouped_bounds(points):
    """Use the closure of each interval. Return variances for the SD field."""
    if not points:
        raise ValueError("empty curve")
    left, right = [], []
    last_x = last_n = 0
    for x, n in points:
        if type(x) is not int or type(n) is not int or x <= last_x or n < last_n:
            raise ValueError("cutoffs must increase and cumulative counts may not decrease")
        left.extend([last_x] * (n - last_n))
        right.extend([x] * (n - last_n))
        last_x, last_n = x, n
    size = len(left)
    if not size:
        raise ValueError("no observations")

    def quantile(a, numerator):
        i, rem = divmod((size - 1) * numerator, 4)
        return Q((4 - rem) * a[i] + rem * a[min(i + 1, size - 1)], 4)

    # For a fixed center the nearest permissible points minimize the
    # sum of squared distances. At a minimum the center is their mean.
    # Between successive endpoints, all outside projections are constant.
    edges = sorted(set(left + right))
    for lo, hi in zip(edges, edges[1:]):
        fixed = [x for x in right if x <= lo] + [x for x in left if x >= hi]
        center = Q(sum(fixed), len(fixed)) if fixed else Q(lo)
        if lo <= center <= hi:
            minimum = sum((center - x) ** 2 for x in fixed) / Q(size)
            break
    else:
        raise ArithmeticError("no variance minimum found")

    # Variance is convex. A maximum over a box occurs at a vertex.
    # For each possible sum retain only the largest sum of squares.
    states = {0: 0}
    for a, b in zip(left, right):
        nxt = {}
        for s, ss in states.items():
            for v in (a, b):
                nxt[s + v] = max(nxt.get(s + v, -1), ss + v * v)
        states = nxt
    maximum = max(Q(size * ss - s * s, size * size) for s, ss in states.items())
    result = {"mean": (Q(sum(left), size), Q(sum(right), size)),
              "sd_pop": (minimum, maximum)}
    for j, name in enumerate(("q1", "median", "q3"), 1):
        result[name] = (quantile(left, j), quantile(right, j))
    return result


def permitted(interval, value, sd=False):
    """Compare exact fractions. Allow half a last displayed unit in either direction."""
    import re
    if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value):
        raise ValueError("expected a nonnegative decimal")
    x = Q(value)
    half = Q(1, 2 * 10 ** len(value.partition(".")[2]))
    lo, hi = max(x - half, Q(0)), x + half
    if sd:
        lo, hi = lo * lo, hi * hi
    return lo <= interval[1] and hi >= interval[0]


def public_curves():
    runpy.run_path(str(ROOT / "check_inputs.py"))["check_or_exit"]()
    curves = {}
    with (ROOT / "aggregate" / "figure3_counts.csv").open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            name = row["cohort"]
            size, points = curves.setdefault(name, (int(row["N"]), []))
            points.append((int(row["cutoff_A"]), int(row["passes"])))
            if int(row["N"]) != size:
                raise ValueError("denominator changed")
    out = {}
    for name, (size, points) in curves.items():
        if points[-1][1] != size:
            raise ValueError("open upper tail. Finite upper bounds require complete coverage")
        out[name] = (size, dict(points)[10], grouped_bounds(points))
    return out


def compare(path, curves):
    """Read one row per curve. Exact count checks are separate from interval checks."""
    failed = []
    remaining = set(curves)
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, strict=True)
        if next(reader, None) != list(FIELDS):
            raise ValueError("expected header " + ",".join(FIELDS))
        for i, row in enumerate(reader, 2):
            if len(row) != len(FIELDS) or row[0] not in remaining:
                raise ValueError(f"unexpected, duplicate or malformed row {i}")
            name = row[0]
            remaining.remove(name)
            size, passed, bounds = curves[name]
            for j, expected in enumerate((size, passed), 1):
                if row[j] != str(expected):
                    failed.append((name, FIELDS[j], "count mismatch"))
            for field, text in zip(STATS, row[3:]):
                if not permitted(bounds[field], text, field == "sd_pop"):
                    failed.append((name, field, "outside marginal bounds"))
    if remaining:
        raise ValueError("missing cohorts")
    return failed


def show(q, sd):
    with localcontext() as ctx:
        ctx.prec = 36
        x = Decimal(q.numerator) / Decimal(q.denominator)
        return format(x.sqrt() if sd else x, ".8f")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summaries", type=Path, help="optional local CSV, see README")
    args = parser.parse_args()
    curves = public_curves()
    if args.summaries:
        failures = compare(args.summaries, curves)
        if failures:
            for row in failures:
                print(" | ".join(row), file=sys.stderr)
            raise SystemExit(1)
        print(f"{len(curves)} cohorts: counts agree and no individual summary is excluded.")
        print("These bounds do not verify exact values or simultaneous feasibility.")
        return
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(["cohort", "N", "passes_at_10", "field", "lower_approx", "upper_approx"])
    for name, (n, passed, bounds) in curves.items():
        for field in STATS:
            w.writerow([name, n, passed, field, *(show(q, field == "sd_pop") for q in bounds[field])])


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, csv.Error) as exc:
        raise SystemExit(f"Check failed: {exc}") from None

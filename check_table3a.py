"""Recalculate published group summaries from anonymous integer totals."""
import csv
import hashlib
import io
import json
import re
import runpy
import sys
from decimal import Decimal as D, ROUND_HALF_UP, localcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COLUMNS = ["row", "n", "sum_milli", "sum_sq_milli", "median_times_2000", "count_ge_700"]
FINGERPRINT = "ee5da3f3b6f1efb26f7223b69c1766cdcf92a2aa46388e73106733bff1b9d100"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_totals(n, s, ss, hits):
    """Necessary constraints on integer scores between 0 and 1000."""
    require(n > 0 and 0 <= hits <= n, "invalid denominator or event count")
    require(700 * hits <= s <= 1000 * hits + 699 * (n-hits), "sum inconsistent with count")
    require(700**2 * hits <= ss <= 1000**2 * hits + 699**2 * (n-hits),
            "second moment inconsistent with count")
    require(s*s <= n*ss and ss <= 1000*s, "impossible second moment")
    require((ss-s) % 2 == 0, "parity mismatch")


def validate(text, lineage):
    table = list(csv.reader(io.StringIO(text), strict=True))
    require(len(table) == 6 and table[0] == COLUMNS, "five labeled rows required")
    groups = {}
    for i, raw in enumerate(table[1:], 1):
        require(len(raw) == len(COLUMNS) and raw[0] == f"T3A-{i:02d}", "unexpected row")
        require(all(re.fullmatch(r"0|[1-9][0-9]{0,15}", x) for x in raw[1:]),
                "expected unsigned decimal integers")
        n, s, ss, med, hits = map(int, raw[1:])
        require(n >= 36 and n % 2 == 0, "wrong group size")
        check_totals(n, s, ss, hits)
        require(0 <= med <= 2000, "invalid scaled median")
        if 2*hits < n:
            require(med <= 1398, "median inconsistent with count")
        if 2*hits > n:
            require(med >= 1400, "median inconsistent with count")
        groups[raw[0]] = n, s, ss, med, hits
    parent, subset = groups["T3A-02"], groups["T3A-03"]
    require(parent[0] == lineage["n_monomer"] == lineage["n_scored"], "pool size mismatch")
    require(subset[0] == lineage["n_selected_monomer"], "subset size mismatch")
    check_totals(*(parent[j] - subset[j] for j in (0, 1, 2, 4)))
    canonical = "".join(",".join(row) + "\n" for row in table)
    require(hashlib.sha256(canonical.encode("ascii")).hexdigest() == FINGERPRINT,
            "table differs from the released totals")
    return groups


def report(group):
    n, s, ss, med, hits = group
    with localcontext() as ctx:
        ctx.prec = 48
        avg = D(s) / (1000*n)
        sd = D(n*ss - s*s).sqrt() / (1000*n)
        median = D(med) / 2000
        return [n, avg.quantize(D("0.001"), rounding=ROUND_HALF_UP),
                sd.quantize(D("0.001"), rounding=ROUND_HALF_UP),
                median.quantize(D("0.0001"), rounding=ROUND_HALF_UP), hits, n]


def main():
    runpy.run_path(str(ROOT / "check_inputs.py"))["check_or_exit"]()
    lineage = json.loads((ROOT / "aggregate/lineage.json").read_text(encoding="utf-8-sig"))
    text = (ROOT / "summaries/table3a.csv").read_text(encoding="utf-8-sig")
    groups = validate(text, lineage)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["row", "N", "mean", "population_sd", "reported_median", "events", "denominator"])
    for name, group in groups.items():
        out.writerow([name, *report(group)])


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, csv.Error) as exc:
        raise SystemExit(f"Table 3A check failed: {exc}") from None

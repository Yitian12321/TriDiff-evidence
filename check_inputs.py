"""Validate the 11 aggregate inputs before checking the reported statistics.

This is a check of the frozen public edition. A successful integrity check
does not establish that the underlying data were collected correctly.
"""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = "2f46b08c9a6f1358cf47a5e326575a17480b6ccb"
HEADERS = {
    "endpoint_counts.csv": "regime,N,both,global_only,local_only,neither",
    "figure3_counts.csv": "cohort,N,cutoff_A,passes",
    "table_s2.csv": "label,group1,group1_pass,group2,group2_pass,total_pass",
    "note_s1_counts.csv": (
        "displacement_A,n_structures,n_directions,n_global_pass,zero_recall,zero_observed"
    ),
}
JSON_INPUTS = {
    "archive_counts.json", "figure3_coordinates.json", "lineage.json",
    "local_review.json", "manifest_counts.json", "membership.json", "systems.json",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_object(pairs):
    obj = {}
    for key, value in pairs:
        require(key not in obj, f"duplicate JSON key {key!r}")
        obj[key] = value
    return obj


def read_input(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        if path.suffix == ".json":
            return json.load(stream, object_pairs_hook=unique_object)
        header = HEADERS[path.name].split(",")
        rows = list(csv.reader(stream, strict=True))
        require(rows and rows[0] == header, "unexpected column names or order")
        for i, row in enumerate(rows[1:], start=2):
            require(len(row) == len(header), f"wrong column count in row {i}")
            for label, cell in zip(header, row):
                if label not in ("regime", "cohort"):
                    require(cell.isascii() and cell.isdecimal(),
                            f"expected a nonnegative integer in row {i}, {label}")
        return rows


def check_content(name, value):
    """Give specific diagnostics for errors that totals or percentages can hide."""
    if name == "endpoint_counts.csv":
        rows = value[1:]
        require([r[0] for r in rows] == ["I", "II", "III", "All"],
                "expected one row per regime followed by the total")
        for regime, n, *cells in rows:
            require(int(n) == sum(map(int, cells)), f"row total mismatch for {regime}")
    elif name == "figure3_counts.csv":
        denominators = {}
        groups = {}
        for group, n, cutoff, passed in value[1:]:
            n = int(n)
            require(n > 0 and int(passed) <= n, "invalid numerator or denominator")
            require(denominators.setdefault(group, n) == n,
                    f"changed denominator within {group}")
            groups.setdefault(group, []).append(int(cutoff))
        cutoffs = [2, 4, 6, 8, 10, 12, 15, 20, 25, 30]
        require(len(groups) == 7 and all(x == cutoffs for x in groups.values()),
                "expected all ten cutoffs once in each of seven series")
    elif name == "table_s2.csv":
        require([r[0] for r in value[1:]] == list("1234567"),
                "expected unique group labels 1 through 7 in order")
        for row in value[1:]:
            block, n, hits, m, other, total = map(int, row)
            require(hits <= n and other <= m and hits + other == total,
                    f"impossible cell counts in group {block}")
    elif name == "membership.json":
        for group, counts in value["groups"].items():
            for source in ("archive", "study"):
                row = counts[source]
                sizes = row["record_counts"]
                require(sum(sizes) == row["n"] and
                        len(sizes) == (counts["systems"] if row["n"] else 0),
                        f"invalid record counts for {group}, {source}")
    elif name == "local_review.json":
        required = {"common_early", "common_groups", "distinct_record_keys", "early",
                    "early_only", "later", "missing_in_second", "newly_evaluated"}
        require(set(value["independent_local_recount"]) == required,
                "independent recount fields are incomplete")
    elif name == "manifest_counts.json":
        fields = {"arm", "backbone", "cid", "glue_len", "sample", "scenario", "target"}
        require(set(value["misaligned_fields"]) == fields, "incomplete alignment fields")


def digest(value):
    encoded = json.dumps(value, sort_keys=True, ensure_ascii=True,
                         separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode("ascii")).hexdigest()


def validate(root=ROOT):
    manifest = read_input(root / "expected" / "input_snapshot.json")
    hashes = manifest["sha256"]
    require(manifest["revision"] == SOURCE and set(hashes) == set(HEADERS) | JSON_INPUTS,
            "wrong input snapshot or incomplete list of references")
    for name, fingerprint in hashes.items():
        try:
            data = read_input(root / "aggregate" / name)
            check_content(name, data)
            require(digest(data) == fingerprint,
                    f"content differs from the public snapshot {SOURCE[:7]}")
        except (ValueError, KeyError, OSError, TypeError, csv.Error) as exc:
            raise ValueError(f"{name}: {exc}") from exc


def check_or_exit():
    try:
        validate()
    except (ValueError, KeyError, OSError, TypeError) as exc:
        raise SystemExit(f"Input check failed: {exc}") from None


if __name__ == "__main__":
    check_or_exit()
    print(f"All 11 aggregate inputs match public snapshot {SOURCE[:7]}.")

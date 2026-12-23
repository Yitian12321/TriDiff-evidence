"""Checks for release-file errors, using throwaway copies of public data."""
import csv
import json
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
module = runpy.run_path(str(ROOT / "check_inputs.py"))
validate = module["validate"]


class SnapshotTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.data = self.work / "aggregate"
        shutil.copytree(ROOT / "aggregate", self.data)
        (self.work / "expected").mkdir()
        shutil.copyfile(ROOT / "expected/input_snapshot.json",
                        self.work / "expected/input_snapshot.json")

    def csv_change(self, filename, change, diagnostic):
        path = self.data / filename
        with path.open(encoding="utf-8-sig", newline="") as fp:
            rows = list(csv.reader(fp))
        change(rows)
        with path.open("w", encoding="utf-8", newline="") as fp:
            csv.writer(fp).writerows(rows)
        with self.assertRaisesRegex(ValueError, diagnostic):
            validate(self.work)

    def json_change(self, filename, change, diagnostic):
        path = self.data / filename
        obj = json.loads(path.read_bytes())
        change(obj)
        path.write_text(json.dumps(obj), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, diagnostic):
            validate(self.work)

    def test_baseline(self):
        validate(self.work)

    def test_formatting(self):
        for path in self.data.iterdir():
            text = path.read_text(encoding="utf-8-sig")
            if path.suffix == ".json":
                obj = json.loads(text)
                text = json.dumps(dict(reversed(list(obj.items()))), separators=(",", ":"))
            path.write_bytes(b"\xef\xbb\xbf" + text.replace("\n", "\r\n").encode())
        validate(self.work)

    def test_chart_zero_rate_denominator(self):
        def change(rows):
            self.assertEqual(rows[1][-1], "0")
            rows[1][1] = str(int(rows[1][1]) + 1)
        self.csv_change("figure3_counts.csv", change, "changed denominator")

    def test_chart_equal_percentage(self):
        def change(rows):
            row = next(row for row in rows[1:] if 0 < int(row[3]) < int(row[1]))
            row[1], row[3] = str(int(row[1])*2), str(int(row[3])*2)
        self.csv_change("figure3_counts.csv", change, "changed denominator")

    def test_duplicate_label(self):
        def change(rows):
            rows[2][0] = rows[1][0]
        self.csv_change("table_s2.csv", change, "unique group labels")

    def test_compensating_impossible_counts(self):
        def change(rows):
            rows[3][2], rows[3][4] = "2", "-1"
            rows[6][2], rows[6][4] = "-1", "2"
        self.csv_change("table_s2.csv", change, "nonnegative integer")

    def test_impossible_counts_without_negative_sign(self):
        def change(rows):
            rows[1][2] = rows[1][5] = str(int(rows[1][1]) + 1)
        self.csv_change("table_s2.csv", change, "impossible cell")

    def test_monotone_but_changed_entry(self):
        def change(rows):
            rows[2][4] = str(int(rows[2][4]) + 1)
        self.csv_change("note_s1_counts.csv", change, "differs from the public snapshot")

    def test_missing_total(self):
        self.csv_change("endpoint_counts.csv", lambda x: x.pop(), "expected one row")

    def test_extra_column(self):
        self.csv_change("endpoint_counts.csv", lambda x: x[0].append("extra"),
                        "unexpected column")

    def test_duplicate_json_key(self):
        path = self.data / "lineage.json"
        data = path.read_text(encoding="utf-8-sig")
        path.write_text(data.replace("{", '{"distinct_inputs":-1,', 1), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
            validate(self.work)

    def test_missing_manifest_field(self):
        self.json_change("manifest_counts.json", lambda d: d["misaligned_fields"].pop("cid"),
                         "incomplete alignment fields")

    def test_empty_recount(self):
        self.json_change("local_review.json", lambda d: d["independent_local_recount"].clear(),
                         "independent recount fields")

    def test_impossible_empty_group(self):
        def change(obj):
            obj["groups"]["survey_only"]["study"]["record_counts"].append(1)
        self.json_change("membership.json", change, "invalid record counts")

    def test_entry_points_stop_before_export(self):
        shutil.copyfile(ROOT / "check_inputs.py", self.work / "check_inputs.py")
        (self.data / "systems.json").unlink()
        for script in ("audit_all.py", "check_lineage.py", "check_overlap.py"):
            with self.subTest(script=script):
                shutil.copyfile(ROOT / script, self.work / script)
                result = subprocess.run([sys.executable, "-I", script, "--export"],
                                        cwd=self.work, capture_output=True, timeout=30)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(b"Input check failed: systems.json", result.stderr)
                self.assertFalse((self.work / "recalculated").exists())


if __name__ == "__main__":
    unittest.main()

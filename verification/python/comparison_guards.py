"""Negative controls for compare_regenerated_data.py: altered copies of the shipped tables must be rejected.

Each case copies verification/data to a temporary directory, alters it, runs the comparison on it as if it had been
regenerated, and requires the listed checks to fail (and the unaltered copy to pass).
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, VERIFICATION  # noqa: E402

rec = Recorder("comparison_guards")
COMPARE = VERIFICATION / "python" / "compare_regenerated_data.py"


def edit_gbh(row, col, value):
    def apply(d):
        path = d / "gbh_table.json"
        table = json.loads(path.read_text())
        table["rows"][row][col] = value(table["rows"][row][col])
        path.write_text(json.dumps(table))      # json writes NaN and Infinity as bare tokens
    return apply


cases = {
    "unaltered": (lambda d: None, set()),
    "nan_interior_cell": (edit_gbh(1, 3, lambda x: float("nan")),
                          {"data.no_nonfinite_numbers", "data.gbh_table_equal_shipped"}),
    "plus_infinity": (edit_gbh(5, 2, lambda x: float("inf")), {"data.no_nonfinite_numbers", "data.gbh_table_equal_shipped"}),
    "minus_infinity": (edit_gbh(7, 6, lambda x: float("-inf")),
                       {"data.no_nonfinite_numbers", "data.gbh_table_equal_shipped"}),
    "cell_plus_one": (edit_gbh(3, 4, lambda x: x + 1), {"data.gbh_table_equal_shipped"}),
    "cell_relative_1e-9": (edit_gbh(10, 9, lambda x: x * (1 + 1e-9)), {"data.gbh_table_equal_shipped"}),
    "raw_file_missing": (lambda d: (d / "raw" / "c8_linear.json").unlink(),
                         {"data.all_files_regenerated", "data.other_files_identical"}),
    "extra_stale_file": (lambda d: (d / "stale.json").write_text("{}"), {"data.all_files_regenerated"}),
    "coefficient_table_byte_change": (lambda d: (d / "coefficient_tables.json").write_text(
        (d / "coefficient_tables.json").read_text() + "\n"), {"data.other_files_identical"}),
}


def overflow_literal(d):
    """Write the valid JSON literal 1e999 (parsed by Python as infinity) into one cell."""
    path = d / "gbh_table.json"
    table = json.loads(path.read_text())
    table["rows"][1][3] = 123.456
    path.write_text(json.dumps(table).replace("123.456", "1e999", 1))


# the same overflowing cell in both the shipped and the regenerated copy: the files are byte-identical, so only the
# finiteness check can catch it
cases["overflow_literal_both_copies"] = (overflow_literal, {"data.no_nonfinite_numbers"})
both_copies = {"overflow_literal_both_copies"}

for name, (alter, must_fail) in cases.items():
    with tempfile.TemporaryDirectory() as tmp:
        fresh = Path(tmp) / "data"
        shutil.copytree(VERIFICATION / "data", fresh, ignore=shutil.ignore_patterns(".DS_Store"))
        alter(fresh)
        out = Path(tmp) / "result.json"
        env = dict(os.environ, DEGUA_DATA_DIR=str(fresh), DEGUA_RESULT=str(out), PYTHONDONTWRITEBYTECODE="1")
        env.pop("DEGUA_SHIPPED_DATA_DIR", None)
        if name in both_copies:
            shipped = Path(tmp) / "shipped"
            shutil.copytree(VERIFICATION / "data", shipped, ignore=shutil.ignore_patterns(".DS_Store"))
            alter(shipped)
            env["DEGUA_SHIPPED_DATA_DIR"] = str(shipped)
        proc = subprocess.run([sys.executable, str(COMPARE)], env=env, capture_output=True, text=True, timeout=600)
        failed = ({c["id"] for c in json.loads(out.read_text())["checks"] if c["status"] != "pass"}
                  if out.exists() else {"<no result>"})
        expected_exit = 0 if not must_fail else 1
        ok = must_fail <= failed and (failed == set() if not must_fail else True) and proc.returncode == expected_exit
        rec.check(f"guard.compare_{name}", "data provenance", "exact", ok,
                  {"failed": sorted(failed), "required": sorted(must_fail), "exit": proc.returncode})
rec.finish()

"""Regenerated tables must equal the shipped ones (release consistency of verification/data).

Runs only when the runner regenerates the data ($DEGUA_DATA_DIR set). Compares the regenerated directory with
verification/data:
- the two directories must hold the same set of files;
- every JSON file must contain only finite numbers: the tokens NaN and Infinity and overflowing literals such as
  1e999 are rejected when parsing, and the parsed values are checked again recursively;
- a file passes if it is byte-identical to the shipped one; otherwise only a semantic comparison is accepted:
  - formulas.json and ltb_coefficients.json: exact symbolic difference zero;
  - gbh_table.json and mkmr_slices.json: every entry finite and within 1e-12 times the largest absolute entry of its
    column (to allow for floating-point differences between Wolfram versions);
  - every other file (coefficient_tables.json, general_coefficients.wl, the Kerr-Newman-de Sitter sample and the raw
    producer outputs in raw/) must be byte-identical.
"""
import json
import math
import os
import re
import sys
from pathlib import Path

import sympy as S
from sympy.parsing.mathematica import parse_mathematica

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, VERIFICATION  # noqa: E402

rec = Recorder("compare_regenerated_data")
fresh_dir = os.environ.get("DEGUA_DATA_DIR")
if not fresh_dir:
    rec.check("data.all_files_regenerated", "data provenance", "exact", False, "DEGUA_DATA_DIR not set: nothing regenerated")
    rec.finish()
# DEGUA_SHIPPED_DATA_DIR is a test hook (python/comparison_guards.py); normal runs compare with verification/data
fresh_root = Path(fresh_dir)
shipped_root = Path(os.environ.get("DEGUA_SHIPPED_DATA_DIR", VERIFICATION / "data"))


def listing(root):
    return sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file() and p.name != ".DS_Store")


def reject_constant(name):
    raise ValueError(f"non-finite number {name}")


def finite_float(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"non-finite number {text}")
    return value


def check_finite(obj):
    if isinstance(obj, float) and not math.isfinite(obj):
        raise ValueError(f"non-finite number {obj}")
    if isinstance(obj, dict):
        for v in obj.values():
            check_finite(v)
    elif isinstance(obj, list):
        for v in obj:
            check_finite(v)
    return obj


def load(path):
    return check_finite(json.loads(path.read_text(), parse_constant=reject_constant, parse_float=finite_float))


shipped_files, fresh_files = listing(shipped_root), listing(fresh_root)
rec.check("data.all_files_regenerated", "data provenance", "exact", shipped_files == fresh_files,
          {"missing": sorted(set(shipped_files) - set(fresh_files)), "extra": sorted(set(fresh_files) - set(shipped_files))})

nonfinite = {}
for root in (shipped_root, fresh_root):
    for rel in listing(root):
        if rel.endswith(".json"):
            try:
                load(root / rel)
            except ValueError as exc:
                nonfinite[f"{root}/{rel}"] = str(exc)[:120]
rec.check("data.no_nonfinite_numbers", "data provenance", "exact", not nonfinite, nonfinite)


def identical(rel):
    a, b = shipped_root / rel, fresh_root / rel
    return a.is_file() and b.is_file() and a.read_bytes() == b.read_bytes()


# ---- formulas: byte-identical or exact symbolic difference zero ----
P, K = S.Function("P"), S.Function("K")


def formulas_equal():
    if identical("formulas.json"):
        return True, "byte-identical"
    fresh, shipped = load(fresh_root / "formulas.json"), load(shipped_root / "formulas.json")
    diffs = {k: S.expand(S.sympify(fresh[k], locals={"P": P, "K": K}) - S.sympify(shipped[k], locals={"P": P, "K": K}))
             for k in shipped}
    return set(fresh) == set(shipped) and all(v == 0 for v in diffs.values()), {k: str(v)[:80] for k, v in diffs.items()}


def read_wl(value):
    value = re.sub(r"Derivative\[(\d+)\]\[(EE|RR)\]\[r\]", lambda m: f"D{m[2]}{m[1]}", value)
    return parse_mathematica(value)


def ltb_equal():
    if identical("ltb_coefficients.json"):
        return True, "byte-identical"
    fresh, shipped = load(fresh_root / "ltb_coefficients.json"), load(shipped_root / "ltb_coefficients.json")
    diffs = {k: S.simplify(read_wl(fresh[k]) - read_wl(shipped[k])) for k in shipped}
    return set(fresh) == set(shipped) and all(v == 0 for v in diffs.values()), {k: str(v)[:80] for k, v in diffs.items()}


def finite_number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def table_difference(fresh_rows, shipped_rows):
    """Largest column-relative difference, or None if shapes differ or any entry is not a finite number."""
    if not isinstance(fresh_rows, list) or not isinstance(shipped_rows, list) or len(fresh_rows) != len(shipped_rows):
        return None
    rows = fresh_rows + shipped_rows
    if not rows or any(not isinstance(r, list) or len(r) != len(rows[0]) for r in rows):
        return None
    if not all(finite_number(x) for r in rows for x in r):
        return None
    worst = 0.0
    for col in range(len(rows[0])):
        scale = max(abs(row[col]) for row in shipped_rows) or 1.0
        worst = max(worst, max(abs(a[col] - b[col]) for a, b in zip(fresh_rows, shipped_rows)) / scale)
    return worst


def table_equal(name, keys):
    rel = f"{name}.json"
    if identical(rel):
        return True, "byte-identical"
    fresh, shipped = load(fresh_root / rel), load(shipped_root / rel)
    worst = {k: table_difference(fresh.get(k), shipped.get(k)) for k in keys}
    same_columns = all(fresh.get(k) == shipped[k] for k in shipped if k.endswith("columns"))
    return (set(fresh) == set(shipped) and same_columns
            and all(w is not None and w < 1e-12 for w in worst.values())), worst


def guarded(fn, *args):
    try:
        return fn(*args)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        return False, f"{type(exc).__name__}: {exc}"[:200]


semantic = {"formulas.json", "ltb_coefficients.json", "gbh_table.json", "mkmr_slices.json"}
for check_id, (ok, details) in (
        ("data.regenerated_equals_shipped", guarded(formulas_equal)),
        ("data.ltb_coefficients_equal_shipped", guarded(ltb_equal))):
    rec.check(check_id, "data provenance", "exact", ok is True, details)
for name, keys in (("gbh_table", ["rows"]), ("mkmr_slices", ["initial", "t=-0.4", "t=0"])):
    ok, details = guarded(table_equal, name, keys)
    rec.check(f"data.{name}_equal_shipped", "data provenance", "diagnostic", ok is True and not nonfinite, details)
others = [rel for rel in shipped_files if rel not in semantic]
not_identical = [rel for rel in others if not identical(rel)]
rec.check("data.other_files_identical", "data provenance", "exact", bool(others) and not not_identical,
          {"compared": others, "different_or_missing": not_identical})
rec.finish()

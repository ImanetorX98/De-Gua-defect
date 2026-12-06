"""Shared result recorder for the Python verification scripts (twin of degua_results.wl).

Usage:
    from degua_results import Recorder
    rec = Recorder("script_id")
    rec.check("id", "claim label", "exact", passed, details)
    rec.finish()   # writes JSON to $DEGUA_RESULT (or stdout) and exits 0/1

Data directory: scripts read and write the coefficient tables in data_dir(), which is $DEGUA_DATA_DIR if set
(the runner sets it to a fresh directory when the producers run) and verification/data otherwise
(the shipped tables).
"""
import json
import os
import platform
import sys
from pathlib import Path

VERIFICATION = Path(__file__).resolve().parent.parent


def data_dir() -> Path:
    env = os.environ.get("DEGUA_DATA_DIR")
    return Path(env) if env else VERIFICATION / "data"


class Recorder:
    def __init__(self, script_id: str):
        self.script_id = script_id
        self.checks = []

    def check(self, check_id: str, claim: str, evidence: str, passed, details="") -> None:
        status = "pass" if passed is True else "fail"
        self.checks.append({"id": check_id, "claim": claim, "evidence": evidence,
                            "status": status, "details": str(details)[:4000]})
        print(f"{status.upper()}  {check_id}  ({claim}, {evidence})", flush=True)

    def finish(self) -> None:
        n_fail = sum(c["status"] != "pass" for c in self.checks)
        try:
            import sympy
            engine_version = f"python {platform.python_version()}, sympy {sympy.__version__}"
        except ImportError:
            engine_version = f"python {platform.python_version()}"
        result = {"schema_version": 1, "script": self.script_id, "engine": "python",
                  "engine_version": engine_version, "checks": self.checks,
                  "n_checks": len(self.checks), "n_pass": len(self.checks) - n_fail, "n_fail": n_fail}
        out = os.environ.get("DEGUA_RESULT")
        if out:
            tmp = Path(out + ".tmp")
            tmp.write_text(json.dumps(result, indent=2))
            tmp.replace(out)
        else:
            print(json.dumps(result, indent=2))
        sys.exit(0 if n_fail == 0 else 1)

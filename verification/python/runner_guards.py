"""Negative controls for run_verification.py: malformed manifests and unsafe run directories must be refused.

Each case writes a manifest to a temporary directory and runs the runner on it with --manifest; the runner must exit
with status 2 (refused before running) or 1 (failed), never 0.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "lib"))
from degua_results import Recorder, VERIFICATION  # noqa: E402

rec = Recorder("runner_guards")
RUNNER = VERIFICATION / "run_verification.py"
good_job = {"id": "structure_checks", "script": "python/structure_checks.py", "engine": "python",
            "profiles": ["quick"], "timeout_s": 600,
            "checks": json.loads((VERIFICATION / "manifest.json").read_text())["jobs"]}
good_job["checks"] = next(j["checks"] for j in good_job["checks"] if j["id"] == "structure_checks")


def run(manifest, extra=(), out_name="out", prepare=None):
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        mpath = tmp / "manifest.json"
        mpath.write_text(manifest if isinstance(manifest, str) else json.dumps(manifest))
        out = tmp / out_name
        if prepare:
            prepare(out)
        proc = subprocess.run([sys.executable, str(RUNNER), "--manifest", str(mpath), "--output-dir", str(out),
                               "--progress", "never", *extra], capture_output=True, text=True, timeout=900)
        return proc.returncode


cases = {
    "empty_job_list": ({"jobs": []}, ["--profile", "quick"], 2, None),
    "no_job_for_profile": ({"jobs": [dict(good_job, profiles=["full"])]}, ["--profile", "quick"], 2, None),
    "duplicate_job_id": ({"jobs": [good_job, good_job]}, ["--profile", "quick"], 2, None),
    "unknown_evidence_kind": ({"jobs": [dict(good_job, checks={k: "numerical" for k in good_job["checks"]})]},
                              ["--profile", "quick"], 2, None),
    "job_id_not_a_string": ({"jobs": [dict(good_job, id=["structure_checks"])]}, ["--profile", "quick"], 2, None),
    "infinite_timeout": ('{"jobs": [' + json.dumps(dict(good_job, timeout_s=1)).replace('"timeout_s": 1', '"timeout_s": 1e999')
                         + ']}', ["--profile", "quick"], 2, None),
    "profiles_not_strings": ({"jobs": [dict(good_job, profiles=[["quick"]])]}, ["--profile", "quick"], 2, None),
    "missing_script": ({"jobs": [dict(good_job, script="python/does_not_exist.py")]}, ["--profile", "quick"], 2, None),
    "malformed_manifest": ("{not json", ["--profile", "quick"], 2, None),
    "expected_check_absent": ({"jobs": [dict(good_job, checks=dict(good_job["checks"], **{"struct.not_reported": "exact"}))]},
                              ["--profile", "quick"], 1, None),
    "nonempty_regeneration_dir": ({"jobs": [dict(good_job, profiles=["full"])]}, ["--profile", "full"], 2,
                                  lambda out: (out / "data").mkdir(parents=True) or (out / "data" / "old.json").write_text("{}")),
}
for name, (manifest, extra, expected, prepare) in cases.items():
    code = run(manifest, extra, prepare=prepare)
    rec.check(f"guard.runner_{name}", "verification harness", "exact", code == expected, {"exit": code, "expected": expected})
# the valid one-job manifest passes, also with a relative output directory
with tempfile.TemporaryDirectory() as tmp:
    mpath = Path(tmp) / "manifest.json"
    mpath.write_text(json.dumps({"jobs": [good_job]}))
    proc = subprocess.run([sys.executable, str(RUNNER), "--manifest", str(mpath), "--output-dir", "rel_out",
                           "--progress", "never", "--profile", "quick"], cwd=tmp, capture_output=True, text=True, timeout=900)
    summary = Path(tmp) / "rel_out" / "summary.json"
    rec.check("guard.runner_valid_relative_output_dir", "verification harness", "exact",
              proc.returncode == 0 and summary.exists() and json.loads(summary.read_text())["status"] == "pass",
              {"exit": proc.returncode})
rec.finish()

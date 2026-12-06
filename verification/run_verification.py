#!/usr/bin/env python3
"""Single entry point for the De-Gua-defect verification suite.

Usage:
    python verification/run_verification.py --profile quick|full|release [--output-dir DIR] [--progress auto|always|never]

Each job is a script listed in verification/manifest.json. The runner executes it with the environment
variable DEGUA_RESULT pointing to a JSON file, validates that file against the manifest (exact set of
check IDs, evidence kinds, statuses, consistent counts) and writes a summary JSON. Success is decided
from the validated JSON and the process exit codes, never from printed text. The exit status is 0 only
if every selected job ran, produced a valid result and passed every check.

In the quick profile the checks read the shipped coefficient tables (verification/data). In the full and release
profiles the producers regenerate the tables into <output-dir>/data, every job reads that directory, and a final
job verifies that the regenerated tables equal the shipped ones.

Python jobs run with the interpreter that runs this script, which must provide the packages in requirements.txt
(sympy, mpmath, numpy, scipy).

The release profile runs the full suite and additionally requires a clean git working tree and a
successful build of the manuscript. It prepares evidence; it does not publish anything.
"""
import argparse
import datetime as dt
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SCHEMA_VERSION = 1
HEARTBEAT_S = 15
EVIDENCE_KINDS = ("exact", "exact-sample", "diagnostic")
ENGINES = ("wolfram", "python")
PROFILES = ("quick", "full", "release")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tool_versions(engines: set) -> dict:
    versions = {"python": platform.python_version(), "platform": platform.platform()}
    if "wolfram" not in engines:
        versions["wolfram"] = "not used by the selected jobs"
    elif shutil.which("wolframscript"):
        try:
            out = subprocess.run(["wolframscript", "-code", "$Version"], capture_output=True, text=True, timeout=120)
            versions["wolfram"] = out.stdout.strip()
        except Exception as exc:  # report, do not hide
            versions["wolfram"] = f"unavailable: {exc}"
    else:
        versions["wolfram"] = "wolframscript not found"
    return versions


def progress(enabled: bool, message: str) -> None:
    if enabled:
        print(message, file=sys.stderr, flush=True)


def run_job(job: dict, out_dir: Path, show: bool, index: int, total: int, data_dir) -> dict:
    script = HERE / job["script"]
    result_file = out_dir / f"{job['id']}.json"
    log_file = out_dir / f"{job['id']}.log"
    record = {"id": job["id"], "script": job["script"], "engine": job["engine"],
              "script_sha256": sha256(script) if script.exists() else None}
    if not script.exists():
        record.update(status="error", reason="script not found")
        return record
    if job["engine"] == "wolfram":
        if not shutil.which("wolframscript"):
            record.update(status="error", reason="wolframscript not found")
            return record
        cmd = ["wolframscript", "-file", str(script)]
    elif job["engine"] == "python":
        cmd = [sys.executable, str(script)]
    else:
        record.update(status="error", reason=f"unknown engine {job['engine']}")
        return record

    env = dict(os.environ, DEGUA_RESULT=str(result_file), PYTHONDONTWRITEBYTECODE="1")
    if data_dir is not None:
        env["DEGUA_DATA_DIR"] = str(data_dir)
    else:
        env.pop("DEGUA_DATA_DIR", None)
    if result_file.exists():
        result_file.unlink()
    start = time.monotonic()
    progress(show, f"[{index}/{total}] {job['id']}: running")
    with log_file.open("w") as log:
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, cwd=script.parent)
        last = start
        timed_out = False
        while proc.poll() is None:
            time.sleep(1)
            now = time.monotonic()
            if now - start > job.get("timeout_s", 1800):
                proc.kill()
                timed_out = True
                break
            if now - last >= HEARTBEAT_S:
                progress(show, f"[{index}/{total}] {job['id']}: still running, {now - start:.0f} s elapsed "
                               "(heartbeat: process alive, no internal progress available)")
                last = now
        proc.wait()
    elapsed = time.monotonic() - start
    record.update(exit_code=proc.returncode, elapsed_s=round(elapsed, 1), log=log_file.name)
    if timed_out:
        record.update(status="error", reason="timeout")
    else:
        record.update(validate(job, result_file, proc.returncode))
    progress(show, f"[{index}/{total}] {job['id']}: {record['status']} ({elapsed:.0f} s)")
    return record


def validate(job: dict, result_file: Path, exit_code: int) -> dict:
    if not result_file.exists():
        return {"status": "error", "reason": "no result JSON written"}
    try:
        data = json.loads(result_file.read_text())
    except json.JSONDecodeError as exc:
        return {"status": "error", "reason": f"malformed JSON: {exc}"}
    if not isinstance(data, dict):
        return {"status": "error", "reason": "result JSON is not an object"}
    checks = data.get("checks")
    if not isinstance(checks, list) or not all(isinstance(c, dict) for c in checks):
        return {"status": "error", "reason": "result JSON has no list of check objects"}
    bad = [c for c in checks if not isinstance(c.get("id"), str) or not isinstance(c.get("evidence"), str)]
    if bad:
        return {"status": "error", "reason": f"{len(bad)} checks without string id or evidence"}
    if not isinstance(data.get("n_checks"), int) or not isinstance(data.get("n_fail"), int):
        return {"status": "error", "reason": "result JSON counts are not integers"}
    problems = []
    if data.get("schema_version") != SCHEMA_VERSION:
        problems.append("wrong schema_version")
    if data.get("script") != job["id"]:
        problems.append(f"script id {data.get('script')!r} does not match job id")
    ids = [c["id"] for c in checks]
    expected = job["checks"]
    if len(ids) != len(set(ids)):
        problems.append("duplicate check IDs")
    missing = sorted(set(expected) - set(ids))
    extra = sorted(set(ids) - set(expected))
    if missing:
        problems.append(f"missing checks: {missing}")
    if extra:
        problems.append(f"unexpected checks: {extra}")
    for c in checks:
        if c.get("status") not in ("pass", "fail"):
            problems.append(f"invalid status for {c.get('id')}")
        if c.get("id") in expected and c.get("evidence") != expected[c["id"]]:
            problems.append(f"evidence kind of {c['id']} is {c.get('evidence')!r}, expected {expected[c['id']]!r}")
    n_fail = sum(1 for c in checks if c.get("status") != "pass")
    if data.get("n_checks") != len(checks) or data.get("n_fail") != n_fail:
        problems.append("inconsistent counts")
    if not checks:
        problems.append("no checks reported")
    if (n_fail == 0) != (exit_code == 0):
        problems.append(f"exit code {exit_code} inconsistent with {n_fail} failed checks")
    failed = [c["id"] for c in checks if c.get("status") != "pass"]
    if problems:
        return {"status": "error", "reason": "; ".join(problems), "failed_checks": failed}
    return {"status": "pass" if not failed else "fail", "failed_checks": failed,
            "n_checks": len(checks), "engine_version": data.get("engine_version")}


def release_checks(show: bool) -> list:
    """Extra requirements of the release profile: clean git tree and a manuscript build."""
    results = []
    if (ROOT / ".git").exists():
        out = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True)
        clean = out.returncode == 0 and out.stdout.strip() == ""
        results.append({"id": "release.git_clean", "status": "pass" if clean else "fail",
                        "details": out.stdout.strip()[:2000]})
    else:
        results.append({"id": "release.git_clean", "status": "error", "details": "not a git repository"})
    paper = ROOT / "paper" / "de_gua_defect.tex"
    if shutil.which("latexmk") and paper.exists():
        progress(show, "release: building the manuscript in a temporary copy")
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copytree(ROOT / "paper", Path(tmp) / "paper")
            build = subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "de_gua_defect.tex"],
                                   cwd=Path(tmp) / "paper", capture_output=True, text=True)
            log = (Path(tmp) / "paper" / "de_gua_defect.log")
            text = log.read_text(errors="ignore") if log.exists() else ""
            bad = [w for w in ("undefined", "Overfull") if w in text]
            ok = build.returncode == 0 and not bad
            results.append({"id": "release.paper_build", "status": "pass" if ok else "fail",
                            "details": f"latexmk exit {build.returncode}; warnings: {bad}"})
    else:
        results.append({"id": "release.paper_build", "status": "error", "details": "latexmk or paper missing"})
    return results


def manifest_problems(manifest, profile: str) -> list:
    """Structural validation of the manifest, before anything runs: an empty or malformed manifest must fail."""
    if not isinstance(manifest, dict) or not isinstance(manifest.get("jobs"), list):
        return ["manifest has no list of jobs"]
    problems, job_ids, check_ids = [], set(), set()
    for k, job in enumerate(manifest["jobs"]):
        if not isinstance(job, dict):
            problems.append(f"job #{k} is not an object")
            continue
        jid = job.get("id")
        if not isinstance(jid, str) or not jid:
            problems.append(f"job #{k} has no string id")
            jid = f"#{k}"
        elif jid in job_ids:
            problems.append(f"duplicate job id {jid}")
        job_ids.add(jid)
        if not isinstance(job.get("engine"), str) or job["engine"] not in ENGINES:
            problems.append(f"{jid}: unknown engine {job.get('engine')!r}")
        if not isinstance(job.get("script"), str) or not (HERE / job["script"]).is_file():
            problems.append(f"{jid}: script {job.get('script')!r} not found")
        profiles = job.get("profiles")
        if (not isinstance(profiles, list) or not profiles
                or any(not isinstance(p, str) or p not in PROFILES for p in profiles)):
            problems.append(f"{jid}: invalid profiles {profiles!r}")
        timeout = job.get("timeout_s")
        if (not isinstance(timeout, (int, float)) or isinstance(timeout, bool) or not math.isfinite(timeout)
                or timeout <= 0):
            problems.append(f"{jid}: invalid timeout_s {timeout!r}")
        checks = job.get("checks")
        if not isinstance(checks, dict) or not checks:
            problems.append(f"{jid}: no expected checks")
            continue
        for cid, kind in checks.items():
            if not isinstance(kind, str) or kind not in EVIDENCE_KINDS:
                problems.append(f"{jid}: check {cid} has unknown evidence kind {kind!r}")
            if cid in check_ids:
                problems.append(f"check id {cid} appears in more than one job")
            check_ids.add(cid)
    selected = "full" if profile == "release" else profile
    if not any(isinstance(j, dict) and isinstance(j.get("profiles"), list) and selected in j["profiles"]
               for j in manifest["jobs"]):
        problems.append(f"no job selected for profile {profile}")
    return problems


def missing_prerequisites(jobs: list) -> list:
    """Check the engines and Python packages before running anything, so that an incomplete environment
    fails at once instead of job by job."""
    problems = []
    if any(j["engine"] == "wolfram" for j in jobs):
        if not shutil.which("wolframscript"):
            problems.append("wolframscript not found on PATH")
        else:
            try:
                probe = subprocess.run(["wolframscript", "-code", "1+1"], capture_output=True, text=True, timeout=120)
                if probe.stdout.strip() != "2":
                    problems.append(f"wolframscript probe failed (exit {probe.returncode}): "
                                    f"{(probe.stdout + probe.stderr).strip()[:300]}")
            except subprocess.TimeoutExpired:
                problems.append("wolframscript probe did not answer within 120 s (kernel or licence unavailable?)")
    if any(j["engine"] == "python" for j in jobs):
        import importlib
        names = [line.split("==")[0].strip() for line in (HERE / "requirements.txt").read_text().splitlines()
                 if line.strip() and not line.startswith("#")]
        absent = []
        for n in names:
            try:
                importlib.import_module(n)
            except Exception:  # a broken installation counts as missing
                absent.append(n)
        if absent:
            problems.append(f"Python packages missing from {sys.executable}: {', '.join(absent)} "
                            f"(install verification/requirements.txt)")
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--profile", choices=["quick", "full", "release"], required=True)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--progress", choices=["auto", "always", "never"], default="auto")
    parser.add_argument("--manifest", type=Path, default=HERE / "manifest.json", help=argparse.SUPPRESS)  # for self-tests
    args = parser.parse_args()
    show = args.progress == "always" or (args.progress == "auto")

    try:
        manifest = json.loads(args.manifest.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        print(f"ERROR manifest: {exc}", file=sys.stderr)
        return 2
    problems = manifest_problems(manifest, args.profile)
    if problems:
        for m in problems:
            print(f"ERROR manifest: {m}", file=sys.stderr)
        print("Nothing was run.", file=sys.stderr)
        return 2
    selected_profile = "full" if args.profile == "release" else args.profile
    jobs = [j for j in manifest["jobs"] if selected_profile in j["profiles"]]
    missing = missing_prerequisites(jobs)
    if missing:
        for m in missing:
            print(f"ERROR {m}", file=sys.stderr)
        print("Nothing was run. See README.md, section 'Running the verification'.", file=sys.stderr)
        return 2
    run_id = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"-{args.profile}"
    # absolute paths: the jobs run with their own directory as working directory
    out_dir = (args.output_dir or (HERE / "results" / run_id)).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    started = dt.datetime.now(dt.timezone.utc).isoformat()
    # quick: consumers read the shipped tables in verification/data;
    # full/release: the producers regenerate every table into a fresh directory, all jobs read it, and
    # compare_regenerated_data checks it against the shipped tables.
    data_dir = None if args.profile == "quick" else out_dir / "data"
    if data_dir is not None:
        # the comparison certifies provenance only if every regenerated table comes from this run
        if data_dir.exists() and any(data_dir.iterdir()):
            print(f"ERROR regeneration directory {data_dir} is not empty; use a new --output-dir", file=sys.stderr)
            return 2
        data_dir.mkdir(parents=True, exist_ok=True)
    records = [run_job(job, out_dir, show, i + 1, len(jobs), data_dir) for i, job in enumerate(jobs)]
    extra = release_checks(show) if args.profile == "release" else []

    all_ok = (len(records) > 0 and len(records) == len(jobs) and all(r["status"] == "pass" for r in records)
              and all(x["status"] == "pass" for x in extra))
    summary = {
        "schema_version": SCHEMA_VERSION, "run_id": run_id, "profile": args.profile,
        "started_utc": started, "finished_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "tools": tool_versions({j["engine"] for j in jobs}), "manifest_sha256": sha256(args.manifest),
        "lib_sha256": {p.name: sha256(p) for p in sorted((HERE / "lib").glob("*")) if p.is_file()},
        "jobs": records, "release_checks": extra,
        "totals": {"jobs": len(records), "jobs_passed": sum(r["status"] == "pass" for r in records),
                   "checks": sum(r.get("n_checks", 0) for r in records)},
        "status": "pass" if all_ok else "fail",
    }
    tmp = out_dir / "summary.json.tmp"
    tmp.write_text(json.dumps(summary, indent=2))
    tmp.replace(out_dir / "summary.json")
    progress(show, f"profile {args.profile}: {summary['status'].upper()} "
                   f"({summary['totals']['jobs_passed']}/{summary['totals']['jobs']} jobs, "
                   f"{summary['totals']['checks']} checks); summary in {out_dir / 'summary.json'}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())

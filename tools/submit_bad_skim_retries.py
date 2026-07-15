#!/usr/bin/env python3
"""
Submit a compact Condor retry JDL for skim chunks whose sidecars show failed
input reads, missing outputs, or zero raw events.

This is intentionally generic for scan-style productions that already have
filelists and original condor_submit/*.jdl files under a skim base.
"""

import argparse
import getpass
import json
import re
import subprocess
import time
from pathlib import Path


def read_json(path):
    with open(path) as fp:
        return json.load(fp)


def job_index_from_filelist(path):
    match = re.search(r"job_(\d+)\.txt$", path.name)
    if not match:
        raise ValueError(f"Cannot parse job index from {path}")
    return int(match.group(1))


def is_bad_job(filelist, small_dir):
    index = job_index_from_filelist(filelist)
    root = small_dir / f"skim_{index:05d}.root"
    meta = small_dir / f"skim_{index:05d}.meta.json"
    if not root.exists() or not meta.exists():
        return True, "missing_output"
    try:
        payload = read_json(meta)
    except Exception:
        return True, "bad_meta"
    n_total = int(payload.get("n_files_total", 0))
    n_processed = int(payload.get("n_files_processed", 0))
    n_failed = int(payload.get("n_files_failed", 0))
    n_missing = int(payload.get("n_files_missing_branches", 0))
    n_raw = int(payload.get("n_raw", 0))
    if n_total <= 0:
        return True, "zero_file_total"
    if n_processed != n_total:
        return True, "incomplete_inputs"
    if n_failed > 0:
        return True, "input_failures"
    if n_missing > 0:
        return True, "missing_branches"
    if n_raw <= 0:
        return True, "zero_nRaw"
    return False, "ok"


def extract_queue_args(jdl_path):
    text = jdl_path.read_text()
    match = re.search(r"queue\s+arguments\s+from\s+\(\s*(.*?)\s*\)\s*$", text, flags=re.S | re.I)
    if not match:
        raise RuntimeError(f"Could not find queue arguments block in {jdl_path}")
    return [line.strip() for line in match.group(1).splitlines() if line.strip()]


def count_user_jobs(owner):
    out = subprocess.check_output(["condor_q", owner, "-autoformat", "ClusterId", "ProcId"], text=True)
    return len([line for line in out.splitlines() if line.strip()])


def wait_for_capacity(n_new_jobs, max_queued_jobs, poll_seconds, owner):
    if max_queued_jobs <= 0:
        return
    if n_new_jobs > max_queued_jobs:
        raise RuntimeError(
            f"Retry would submit {n_new_jobs} jobs, more than --maxQueuedJobs={max_queued_jobs}."
        )
    while True:
        current = count_user_jobs(owner)
        projected = current + n_new_jobs
        if projected <= max_queued_jobs:
            print(f"[INFO] Queue capacity available: {current} existing + {n_new_jobs} retry <= {max_queued_jobs}.")
            return
        print(f"[WAIT] {owner} has {current} jobs; retry would reach {projected}>{max_queued_jobs}. Sleeping {poll_seconds}s.")
        time.sleep(poll_seconds)


def build_retry_jdl(path, executable, args_lines, logdir, request_memory):
    logdir.mkdir(parents=True, exist_ok=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = f"""universe              = vanilla
executable            = {executable}
should_transfer_files = NO
getenv                = True
request_cpus          = 1
request_memory        = {request_memory}
+JobFlavour           = "workday"
log                   = {logdir}/condor.$(Cluster).log
output                = {logdir}/condor.$(Cluster).$(Process).out
error                 = {logdir}/condor.$(Cluster).$(Process).err

queue arguments from (
{chr(10).join(args_lines)}
)
"""
    path.write_text(payload)


def main():
    ap = argparse.ArgumentParser(description="Retry skim chunks with failed/missing sidecars.")
    ap.add_argument("--skimBase", required=True, help="Skim base containing per-flavor filelists/smallchunks/condor_submit.")
    ap.add_argument("--tagGlob", default="*", help="Flavor/tag glob below skimBase, e.g. f*dr*.")
    ap.add_argument("--requestMemory", type=int, default=4096)
    ap.add_argument("--maxQueuedJobs", type=int, default=5000)
    ap.add_argument("--queuePollSeconds", type=int, default=300)
    ap.add_argument("--summaryOnly", action="store_true", help="Only print the bad-chunk summary; do not write a retry JDL.")
    ap.add_argument("--dryRun", action="store_true")
    args = ap.parse_args()

    base = Path(args.skimBase)
    retry_lines = []
    reason_counts = {}
    missing_jdls = []

    for tag_dir in sorted(p for p in base.glob(args.tagGlob) if p.is_dir()):
        for filelist_dir in sorted((tag_dir / "filelists").glob("*")):
            if not filelist_dir.is_dir():
                continue
            sample_tag = filelist_dir.name
            small_dir = tag_dir / "smallchunks" / sample_tag
            jdl_path = tag_dir / "condor_submit" / f"{sample_tag}.jdl"
            if not jdl_path.exists():
                missing_jdls.append(str(jdl_path))
                continue
            queue_args = extract_queue_args(jdl_path)
            args_by_input = {}
            for line in queue_args:
                match = re.search(r"--inputList\s+(\S+)", line)
                if match:
                    args_by_input[match.group(1)] = line
            for filelist in sorted(filelist_dir.glob("job_*.txt")):
                bad, reason = is_bad_job(filelist, small_dir)
                if not bad:
                    continue
                key = str(filelist)
                line = args_by_input.get(key)
                if line is None:
                    # Be tolerant of relative path normalization differences.
                    line = next((candidate for candidate in queue_args if key in candidate), None)
                if line is None:
                    print(f"[WARN] Could not find queue args for {filelist}; skipping retry.")
                    continue
                retry_lines.append(line)
                reason_counts[reason] = reason_counts.get(reason, 0) + 1

    print(f"[INFO] Found {len(retry_lines)} bad skim chunk(s) to retry in {base}.")
    for reason, count in sorted(reason_counts.items()):
        print(f"       {reason}: {count}")
    if missing_jdls:
        print(f"[WARN] Missing {len(missing_jdls)} original JDL(s); first few:")
        for item in missing_jdls[:5]:
            print(f"       {item}")
    if not retry_lines:
        print("[OK] No bad chunks found.")
        return
    if args.summaryOnly:
        print("[SUMMARY] Not writing a retry JDL.")
        return

    stamp = time.strftime("%Y%m%d_%H%M%S")
    jdl = base / "condor_retry" / f"retry_bad_{stamp}.jdl"
    logdir = base / "condor_retry_logs" / stamp
    build_retry_jdl(jdl, "tools/skim_dataset.py", retry_lines, logdir, args.requestMemory)
    print(f"[OK] Retry JDL: {jdl}")
    print(f"[OK] Retry logs: {logdir}")

    if args.dryRun:
        print("[DRYRUN] Not submitting retry JDL.")
        return

    wait_for_capacity(len(retry_lines), args.maxQueuedJobs, args.queuePollSeconds, getpass.getuser())
    subprocess.check_call(["condor_submit", str(jdl)])


if __name__ == "__main__":
    main()

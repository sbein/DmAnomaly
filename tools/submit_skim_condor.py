#!/usr/bin/env python3
import argparse
import getpass
import math
import os, re
import shutil
import subprocess
import time
from pathlib import Path

# local import: your samples.py
import samples
from utils import *


DEFAULT_REDIRECTOR = "root://cms-xrd-global.cern.ch/"
DEFAULT_REDIRECTOR = "root://cmsxrootd.fnal.gov/"

def ensure_dirs(base_out, tag):
    base = Path(base_out)
    print('trying to do a dir creation', tag)
    (base / "smallchunks" / tag).mkdir(parents=True, exist_ok=True)
    (base / "filelists" / tag).mkdir(parents=True, exist_ok=True)
    return base

def das_list_files(dataset, instance="prod/global"):
    cmd = [dasgoclient_executable(), "-query", f"file dataset={dataset} instance={instance}"]
    out = subprocess.check_output(cmd, text=True, env=external_tool_env())
    files = [ln.strip() for ln in out.splitlines() if ln.strip().startswith("/store/")]
    if not files:
        raise RuntimeError(f"DAS returned no /store files for {dataset}; raw output was: {out!r}")
    return files

def chunk_list(lst, n):
    for i in range(0, len(lst), n):
        yield lst[i:i+n]

def write_filelist(path, files):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        for x in files:
            f.write(x + "\n")

def safe_name(s: str) -> str:
    # Turn "/JetMET0/Run2024G-PromptReco-v1/NANOAOD" into "JetMET0_Run2024G-PromptReco-v1_NANOAOD"
    s = s.strip()
    s = s.lstrip("/")                 # avoid absolute paths
    s = s.replace("/", "_")
    s = re.sub(r"[^A-Za-z0-9._+-]+", "_", s)
    s = re.sub(r"_+", "_", s).strip("_")
    return s
    
def clean_existing_tag_outputs(base_out, tag, filelists_dir, smallchunks_dir):
    trash_dir = Path(base_out) / "trash" / f"{tag}__{int(time.time())}_{os.getpid()}"
    moved = []

    def move_to_trash(path, subdir):
        target_dir = trash_dir / subdir
        target_dir.mkdir(parents=True, exist_ok=True)
        target = target_dir / path.name
        shutil.move(str(path), str(target))
        moved.append(target)

    for path in sorted(filelists_dir.glob("job_*.txt")):
        move_to_trash(path, "filelists")
    for pattern in ("skim_*.root", "skim_*.cutflow.csv", "skim_*.meta.json"):
        for path in sorted(smallchunks_dir.glob(pattern)):
            move_to_trash(path, "smallchunks")

    if not moved:
        print("[INFO] No pre-existing exact-tag output/filelist files to clean.")
        return

    subprocess.Popen(
        ["rm", "-rf", str(trash_dir)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )
    print(
        f"[INFO] Moved {len(moved)} pre-existing tag output/filelist file(s) to "
        f"{trash_dir}; background removal started."
    )


def warn_if_existing_outputs(filelists_dir, smallchunks_dir):
    existing_chunks = sorted(smallchunks_dir.glob("skim_*.root"))
    existing_filelists = sorted(filelists_dir.glob("job_*.txt"))
    if existing_chunks or existing_filelists:
        print(
            f"[WARN] Existing outputs already present for this tag "
            f"({len(existing_chunks)} skim ROOT file(s), {len(existing_filelists)} filelist(s))."
        )
        print(
            "[WARN] Matching filenames will be overwritten, but stale extra chunks can survive "
            "if --filesPerJob/--maxFiles changed. Cleaning is enabled by default; this warning usually means "
            "--no-cleanExistingOutputs was used."
        )


def count_user_jobs(owner):
    out = subprocess.check_output(["condor_q", owner, "-autoformat", "ClusterId", "ProcId"], text=True)
    return len([line for line in out.splitlines() if line.strip()])


def wait_for_queue_capacity(n_new_jobs, max_queued_jobs, poll_seconds, owner):
    if max_queued_jobs <= 0:
        return
    if n_new_jobs > max_queued_jobs:
        raise RuntimeError(
            f"Refusing to wait forever: this submission has {n_new_jobs} jobs, "
            f"larger than --maxQueuedJobs={max_queued_jobs}."
        )
    while True:
        current = count_user_jobs(owner)
        projected = current + n_new_jobs
        if projected <= max_queued_jobs:
            print(f"[INFO] Queue capacity available: {current} existing + {n_new_jobs} new <= {max_queued_jobs}.")
            return
        print(
            f"[WAIT] {owner} has {current} queued/running jobs; adding {n_new_jobs} would reach "
            f"{projected} > {max_queued_jobs}. Sleeping {poll_seconds}s before retrying."
        )
        time.sleep(poll_seconds)


def make_jdl(jdl_path, exe, args_lines, logdir, request_memory):
    jdl = f"""universe              = vanilla
executable            = {exe}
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
    jdl_path.parent.mkdir(parents=True, exist_ok=True)
    jdl_path.write_text(jdl)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dryRun", action="store_true")
    ap.add_argument("--year", default="2024")
    ap.add_argument("--isData", action="store_true")
    ap.add_argument("--filesPerJob", type=int, default=5)
    ap.add_argument("--maxFiles", type=int, default=0)
    ap.add_argument("--redirector", default=DEFAULT_REDIRECTOR)
    ap.add_argument("--outBase", default="skims")
    ap.add_argument("--requestMemory", type=int, default=4096, help="Requested memory per Condor job in MB.")
    ap.add_argument("--maxQueuedJobs", type=int, default=5000, help="Wait before submit if owner queue would exceed this size; <=0 disables.")
    ap.add_argument("--queuePollSeconds", type=int, default=300, help="Polling interval while waiting for queue capacity.")
    ap.add_argument("--noQueueWait", action="store_true", help="Submit immediately without checking the owner queue size.")
    ap.add_argument(
        "--cleanExistingOutputs",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Clear exact-tag skim outputs and filelists before preparing replacement jobs; default is true.",
    )
    ap.add_argument("--region", default="sr0l")
    ap.add_argument("--configDir", default="configs")
    ap.add_argument("--era", default="2024")
    ap.add_argument("--lumiMask", default="")
    ap.add_argument("--doDYClean", action="store_true")
    ap.add_argument("--dyLepton", choices=["mu","el"], default="mu")
    ap.add_argument("--dyJetDrKill", type=float, default=None, help="Override dR for DY lepton-jet cleaning.")
    ap.add_argument("--dyJetLeptonFractionMin", type=float, default=None, help="Override lepton/jet pT fraction threshold for DY jet removal.")
    ap.add_argument(
        "--diagnosticKeepAll",
        action="store_true",
        help="Pass --diagnosticKeepAll to the skimmer for compact all-event cut-stage diagnostic skims.",
    )
    ap.add_argument(
        "--reuseFilelistsFromBase",
        default="",
        help="Reuse existing filelists from this skim base instead of querying DAS again; useful for parameter scans over identical inputs.",
    )
    ap.add_argument("--dasInstance", default="prod/global")
    ap.add_argument("--skimExe", default="tools/skim_dataset.py")
    ap.add_argument("--dasDataset", action="store_true", help="If set, run condor_submit. Otherwise just prepares files.")
    ap.add_argument("dataset", help="Full DAS dataset name, e.g. /JetMET0/Run2024G-PromptReco-v1/NANOAOD")
    args = ap.parse_args()


    dataset = args.dataset
    primary = dataset.split('/')[1]

    tag = f"{safe_name(dataset)}__{args.region}"

    
    base = ensure_dirs(args.outBase, tag)
    if 'Summer24' in dataset: year = '2024'
    else: year = args.year

    
    
    print('trying to do a dir creation', tag)
    logdir = base / "condor_logs" / tag
    logdir.mkdir(parents=True, exist_ok=True)

    # Resolve file list, or reuse already materialized filelists for repeated
    # parameter scans over identical datasets.
    reused_filelists = []
    if args.reuseFilelistsFromBase:
        if args.maxFiles and args.maxFiles > 0:
            raise RuntimeError("--maxFiles is not supported together with --reuseFilelistsFromBase")
        source_filelists_dir = Path(args.reuseFilelistsFromBase) / "filelists" / tag
        reused_filelists = sorted(source_filelists_dir.glob("job_*.txt"))
        if not reused_filelists:
            raise RuntimeError(f"No reusable filelists found in {source_filelists_dir}")
        if args.isData:
            xsec = 0.0
        else:
            xsec = samples.xsec_pb[year][primary]
        files = []
        print(f"[INFO] Reusing {len(reused_filelists)} filelist(s) from {source_filelists_dir}")
    elif args.dryRun:
        # In dry-run mode you likely have local globs; pass a prepared filelist externally.
        # Here we assume user supplies a local filelist path or you hardcode patterns.
        raise RuntimeError("For dryRun submission, provide your own local file list logic (private patterns) or extend this script.")
    else:
        if args.isData:
            store_files = das_list_files(dataset, instance=args.dasInstance)
            files = [args.redirector.rstrip("/") + "//" + sf.lstrip("/") for sf in store_files]
            xsec = 0.0
        else:
            # MC: primary is a PRIMARY DATASET NAME key in samples.py maps
            # Convert primary name to full DAS dataset
            das_dataset = samples.das_nanoaod[year][primary]
            store_files = das_list_files(das_dataset, instance=args.dasInstance)
            files = [args.redirector.rstrip("/") + "//" + sf.lstrip("/") for sf in store_files]
            xsec = samples.xsec_pb[year][primary]

    if args.maxFiles and args.maxFiles > 0:
        files = files[:args.maxFiles]

    # split into jobs
    filelists_dir = base / "filelists" / tag
    smallchunks_dir = base / "smallchunks" / tag
    if args.cleanExistingOutputs:
        clean_existing_tag_outputs(base, tag, filelists_dir, smallchunks_dir)
    else:
        warn_if_existing_outputs(filelists_dir, smallchunks_dir)

    args_lines = []
    if reused_filelists:
        filelist_jobs = []
        for ij, source_filelist in enumerate(reused_filelists):
            fl = filelists_dir / f"job_{ij:05d}.txt"
            shutil.copy2(source_filelist, fl)
            filelist_jobs.append(fl)
    else:
        filelist_jobs = []
        for ij, chunk in enumerate(chunk_list(files, args.filesPerJob)):
            fl = filelists_dir / f"job_{ij:05d}.txt"
            write_filelist(fl, chunk)
            filelist_jobs.append(fl)

    for ij, fl in enumerate(filelist_jobs):
        out_root = smallchunks_dir / f"skim_{ij:05d}.root"

        cli = [
            f"--inputList {fl}",
            f"--outFile {out_root}",
            f"--region {args.region}",
            f"--configDir {args.configDir}",
            f"--era {args.era}",
        ]
        if args.isData:
            cli.append("--isData")
            if args.lumiMask:
                cli.append(f"--lumiMask {args.lumiMask}")
        else:
            cli.append(f"--xsec {xsec}")

        if args.doDYClean:
            cli.append("--doDYClean")
            cli.append(f"--dyLepton {args.dyLepton}")
        if args.dyJetDrKill is not None:
            cli.append(f"--dyJetDrKill {args.dyJetDrKill}")
        if args.dyJetLeptonFractionMin is not None:
            cli.append(f"--dyJetLeptonFractionMin {args.dyJetLeptonFractionMin}")
        if args.diagnosticKeepAll:
            cli.append("--diagnosticKeepAll")

        args_lines.append(" ".join(cli))

    jdl_path = base / "condor_submit" / f"{tag}.jdl"
    make_jdl(
        jdl_path,
        exe=args.skimExe,
        args_lines=args_lines,
        logdir=str(logdir),
        request_memory=args.requestMemory,
    )

    print(f"[OK] Prepared {len(args_lines)} jobs")
    print(f"     JDL: {jdl_path}")
    print(f"     Outputs: {smallchunks_dir}")

    if not args.noQueueWait:
        wait_for_queue_capacity(
            len(args_lines),
            args.maxQueuedJobs,
            args.queuePollSeconds,
            getpass.getuser(),
        )
    subprocess.check_call(["condor_submit", str(jdl_path)])


if __name__ == "__main__":
    main()

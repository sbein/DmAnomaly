#!/usr/bin/env python3
"""Submit one manifest-defined dataset group through submit_skim_condor.py."""

import argparse
import subprocess

import samples
from analysis_config import load_dataset_manifest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, help="Manifest group, e.g. jetmet, znunu, dy, wlnu.")
    ap.add_argument("--region", required=True)
    ap.add_argument("--kind", choices=["data", "mc"], required=True)
    ap.add_argument("--filesPerJob", type=int, default=3)
    ap.add_argument("--maxFiles", type=int, default=0)
    ap.add_argument("--outBase", default="skims")
    ap.add_argument("--requestMemory", type=int, default=4096)
    ap.add_argument("--maxQueuedJobs", type=int, default=5000)
    ap.add_argument("--queuePollSeconds", type=int, default=300)
    ap.add_argument("--noQueueWait", action="store_true")
    ap.add_argument("--cleanExistingOutputs", action=argparse.BooleanOptionalAction, default=True)
    ap.add_argument("--configDir", default="configs")
    ap.add_argument("--era", default="2024")
    ap.add_argument("--lumiMask", default="")
    ap.add_argument("--dyJetDrKill", type=float, default=None, help="Pass-through override for DY lepton-jet cleaning dR.")
    ap.add_argument("--dyJetLeptonFractionMin", type=float, default=None, help="Pass-through override for DY lepton/jet pT fraction threshold.")
    ap.add_argument("--reuseFilelistsFromBase", default="", help="Pass-through cached skim base whose filelists should be reused.")
    ap.add_argument("--prepareOnly", action="store_true")
    args = ap.parse_args()

    manifest = load_dataset_manifest(args.configDir)
    datasets = manifest[args.kind][args.group]

    for item in datasets:
        dataset = item if args.kind == "data" else samples.das_nanoaod[args.era][item]
        cmd = [
            "python3",
            "tools/submit_skim_condor.py",
            "--filesPerJob",
            str(args.filesPerJob),
            "--region",
            args.region,
            "--configDir",
            args.configDir,
            "--era",
            args.era,
            "--outBase",
            args.outBase,
            "--requestMemory",
            str(args.requestMemory),
            "--maxQueuedJobs",
            str(args.maxQueuedJobs),
            "--queuePollSeconds",
            str(args.queuePollSeconds),
        ]
        if args.noQueueWait:
            cmd.append("--noQueueWait")
        if not args.cleanExistingOutputs:
            cmd.append("--no-cleanExistingOutputs")
        if args.maxFiles > 0:
            cmd += ["--maxFiles", str(args.maxFiles)]
        if args.dyJetDrKill is not None:
            cmd += ["--dyJetDrKill", str(args.dyJetDrKill)]
        if args.dyJetLeptonFractionMin is not None:
            cmd += ["--dyJetLeptonFractionMin", str(args.dyJetLeptonFractionMin)]
        if args.reuseFilelistsFromBase:
            cmd += ["--reuseFilelistsFromBase", args.reuseFilelistsFromBase]
        if args.kind == "data":
            cmd.append("--isData")
            if args.lumiMask:
                cmd += ["--lumiMask", args.lumiMask]
        cmd.append(dataset)

        print("[CMD]", " ".join(cmd))
        if not args.prepareOnly:
            subprocess.check_call(cmd)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Prepare and run a small scan of the DY dimuon jet-cleaning parameters.

The target Z->nunu skim is reused from the nominal production.  Each scan point
only reskims the DY->mumu proxy with a different lepton-dominated jet removal
working point, then makes the standard cleaned-DY closure plots in its own web
folder.
"""

import argparse
import json
import random
import shlex
import subprocess
import sys
from pathlib import Path


DEFAULT_WHIPHTML = "/data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py"
DEFAULT_INDEX_ROOT = "/afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly"
DEFAULT_DIR_INDEXER = "/afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py"
DEFAULT_INDEX_TEMPLATE = "/afs/desy.de/user/b/beinsam/www/templates/default.html"


def load_json(path):
    with open(path) as fp:
        return json.load(fp)


def write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fp:
        json.dump(payload, fp, indent=2, sort_keys=True)
        fp.write("\n")


def point_tag(frac, dr):
    return f"f{int(round(frac * 100)):03d}dr{int(round(dr * 100)):03d}"


def generate_points(
    n_points,
    seed,
    include_default=True,
    frac_min=0.50,
    frac_max=1.00,
    dr_min=0.25,
    dr_max=0.55,
):
    points = []
    seen = set()

    def add(frac, dr, label=None):
        frac = round(float(frac), 2)
        dr = round(float(dr), 2)
        tag = label or point_tag(frac, dr)
        if tag in seen:
            return
        seen.add(tag)
        points.append(
            {
                "tag": tag,
                "dy_jet_lepton_fraction_min": frac,
                "dy_jet_dr_kill": dr,
            }
        )

    if include_default:
        add(0.75, 0.40, "f075dr040")

    rng = random.Random(seed)
    while len(points) < n_points:
        add(rng.uniform(frac_min, frac_max), rng.uniform(dr_min, dr_max))

    return points


def build_scan_configs(args):
    points = generate_points(
        args.nPoints,
        args.seed,
        include_default=not args.noDefaultPoint,
        frac_min=args.fracMin,
        frac_max=args.fracMax,
        dr_min=args.drMin,
        dr_max=args.drMax,
    )
    base = load_json(args.baseConfig)
    config_dir = Path(args.configOutDir)
    config_dir.mkdir(parents=True, exist_ok=True)

    configs = []
    for point in points:
        tag = point["tag"]
        cfg = json.loads(json.dumps(base))
        cfg["scan_point"] = point
        cfg["output_dir"] = f"{args.plotBase}/{tag}"
        cfg["web_dir"] = f"{args.webBase}/{tag}"
        cfg["proxy"]["files"] = [f"{args.skimBase}/{tag}/bigchunks/DY__cr2l_mumu.root"]
        cfg["publish_scripts"] = [
            "tools/plot_zll_cleaning_closure.py",
            "tools/run_zll_cleaning_scan.py",
        ]
        cfg["gallery_image_width_px"] = int(args.galleryWidth)
        cfg["proxy"]["legend_label"] = (
            f"Cleaned DY f_{{#mu/j}}>{point['dy_jet_lepton_fraction_min']:.2f}, "
            f"#DeltaR<{point['dy_jet_dr_kill']:.2f}"
        )
        cfg_path = config_dir / f"zll_cleaning_closure_{tag}.json"
        write_json(cfg_path, cfg)
        configs.append(cfg_path)

    write_json(
        config_dir / "scan_points.json",
        {
            "seed": args.seed,
            "frac_min": args.fracMin,
            "frac_max": args.fracMax,
            "dr_min": args.drMin,
            "dr_max": args.drMax,
            "points": points,
        },
    )
    write_command_script(args, points, configs)
    print(f"[DONE] Wrote {len(points)} scan config(s) under {config_dir}")
    print(f"[DONE] Command runbook: {args.commandScript}")
    return points, configs


def quote_cmd(cmd):
    return " ".join(shlex.quote(str(piece)) for piece in cmd)


def submit_cmd(args, point):
    cmd = [
        "python3",
        "tools/submit_from_manifest.py",
        "--kind",
        "mc",
        "--group",
        "dy",
        "--region",
        "cr2l_mumu",
        "--filesPerJob",
        str(args.filesPerJob),
        "--outBase",
        f"{args.skimBase}/{point['tag']}",
        "--requestMemory",
        str(args.requestMemory),
        "--dyJetDrKill",
        f"{point['dy_jet_dr_kill']:.2f}",
        "--dyJetLeptonFractionMin",
        f"{point['dy_jet_lepton_fraction_min']:.2f}",
    ] + (["--maxFiles", str(args.maxFiles)] if args.maxFiles > 0 else [])
    if args.reuseFilelistsFromBase:
        cmd += ["--reuseFilelistsFromBase", args.reuseFilelistsFromBase]
    return cmd


def merge_cmd(args, point):
    return [
        "python3",
        "tools/mergechunks.py",
        "--year",
        args.era,
        "--skimBase",
        f"{args.skimBase}/{point['tag']}",
    ]


def plot_cmd(config):
    return ["python3", "tools/plot_zll_cleaning_closure.py", "--config", str(config)]


def publish_cmd(args, configs):
    cmd = ["python3", "tools/publish_plots.py"]
    for config in configs:
        cmd += ["--config", str(config)]
    cmd += [
        "--clean",
        "--whiphtml",
        args.whiphtml,
        "--refreshIndexRoot",
        args.refreshIndexRoot,
        "--dirIndexer",
        args.dirIndexer,
        "--indexTemplate",
        args.indexTemplate,
    ]
    return cmd


def point_skim_base(args, point):
    return Path(args.skimBase) / point["tag"]


def point_big_proxy(args, point):
    return point_skim_base(args, point) / "bigchunks" / "DY__cr2l_mumu.root"


def collect_point_status(args, point):
    base = point_skim_base(args, point)
    filelists = sorted((base / "filelists").glob("*/*.txt"))
    roots = sorted((base / "smallchunks").glob("*/*.root"))
    metas = sorted((base / "smallchunks").glob("*/*.meta.json"))

    totals = {
        "tag": point["tag"],
        "filelists": len(filelists),
        "roots": len(roots),
        "metas": len(metas),
        "files_total": 0,
        "files_processed": 0,
        "files_failed": 0,
        "files_missing_branches": 0,
        "n_raw": 0,
        "n_after_preselection": 0,
        "bad_meta": 0,
        "big_proxy": point_big_proxy(args, point).exists(),
    }
    for meta_path in metas:
        try:
            meta = load_json(meta_path)
        except Exception as exc:
            totals["bad_meta"] += 1
            totals.setdefault("errors", []).append(f"{meta_path}: {type(exc).__name__}: {exc}")
            continue
        totals["files_total"] += int(meta.get("n_files_total", 0))
        totals["files_processed"] += int(meta.get("n_files_processed", 0))
        totals["files_failed"] += int(meta.get("n_files_failed", 0))
        totals["files_missing_branches"] += int(meta.get("n_files_missing_branches", 0))
        totals["n_raw"] += int(meta.get("n_raw", 0))
        totals["n_after_preselection"] += int(meta.get("n_after_preselection", 0))
    return totals


def status_bad_reasons(status, require_big=False, reference_n_raw=None):
    reasons = []
    if status["filelists"] == 0:
        reasons.append("no_filelists")
    if status["roots"] == 0:
        reasons.append("no_roots")
    if status["metas"] == 0:
        reasons.append("no_metas")
    if status["filelists"] > 0 and status["roots"] != status["filelists"]:
        reasons.append("missing_roots")
    if status["filelists"] > 0 and status["metas"] != status["filelists"]:
        reasons.append("missing_metas")
    if status["roots"] != status["metas"]:
        reasons.append("root_meta_mismatch")
    if status["bad_meta"] > 0:
        reasons.append("bad_meta")
    if status["files_processed"] == 0:
        reasons.append("no_processed_inputs")
    if status["files_total"] > 0 and status["files_processed"] != status["files_total"]:
        reasons.append("incomplete_inputs")
    if status["n_raw"] == 0:
        reasons.append("zero_nRaw")
    if reference_n_raw is not None and status["n_raw"] not in (0, reference_n_raw):
        reasons.append("nRaw_mismatch")
    if status["files_failed"] > 0:
        reasons.append("input_failures")
    if status["files_missing_branches"] > 0:
        reasons.append("missing_branches")
    if require_big and not status["big_proxy"]:
        reasons.append("missing_bigDY")
    return reasons


def print_scan_status(args, points, require_big=False):
    statuses = [collect_point_status(args, point) for point in points]
    nonzero_raw = sorted({status["n_raw"] for status in statuses if status["n_raw"] > 0})
    reference_n_raw = nonzero_raw[-1] if len(nonzero_raw) > 1 else (nonzero_raw[0] if nonzero_raw else None)
    print(
        "tag        filelists roots metas files(proc/fail/miss/total) "
        "nRaw nPre bigDY status"
    )
    bad = []
    for status in statuses:
        reasons = status_bad_reasons(status, require_big=require_big, reference_n_raw=reference_n_raw)
        if reasons:
            bad.append(status)
        label = "OK" if not reasons else "BAD(" + ",".join(reasons[:3]) + (",..." if len(reasons) > 3 else "") + ")"
        print(
            f"{status['tag']:10s} "
            f"{status['filelists']:9d} {status['roots']:5d} {status['metas']:5d} "
            f"{status['files_processed']:5d}/{status['files_failed']:<5d}/"
            f"{status['files_missing_branches']:<5d}/{status['files_total']:<5d} "
            f"{status['n_raw']:8d} {status['n_after_preselection']:6d} "
            f"{str(status['big_proxy']):5s} {label}"
        )
    if bad:
        print()
        print("[WARN] Scan production is not ready for downstream plotting.")
        print("[WARN] Common causes: Condor jobs still held/running, XRootD input read failures, or missing merge products.")
        if len(nonzero_raw) > 1:
            print("[WARN] nRaw differs across scan points; do not compare cleaning working points until this is fixed.")
        print("[WARN] Inspect held jobs with: condor_q -hold beinsam -af ClusterId ProcId HoldReason | head -80")
        print("[WARN] Inspect one failed job log under: <skimBase>/<tag>/condor_logs/")
    return statuses, bad


def write_command_script(args, points, configs):
    script = Path(args.commandScript)
    script.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "#!/usr/bin/env bash",
        "source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh",
        "set -euo pipefail",
        "",
        "normal_proxy=\"/afs/desy.de/user/${USER:0:1}/${USER}/k5-ca-proxy.pem\"",
        "if [[ -r \"$normal_proxy\" ]]; then",
        "  export X509_USER_PROXY=\"$normal_proxy\"",
        "  echo \"[INFO] Using X509_USER_PROXY=$X509_USER_PROXY\"",
        "elif [[ -n \"${X509_USER_PROXY:-}\" && ! -r \"$X509_USER_PROXY\" ]]; then",
        "  echo \"[WARN] X509_USER_PROXY is set but unreadable: $X509_USER_PROXY\"",
        "  unset X509_USER_PROXY",
        "fi",
        "",
        "# 1. Submit the DY proxy scan skims. Wait for Condor to finish before merging.",
    ]
    lines.extend(quote_cmd(submit_cmd(args, point)) for point in points)
    lines += [
        "",
        "# 2. After the scan skims finish, merge each flavor.",
    ]
    lines.extend(quote_cmd(merge_cmd(args, point)) for point in points)
    lines += [
        "",
        "# 3. Draw the cleaned-DY closure plots for each flavor.",
    ]
    lines.extend(quote_cmd(plot_cmd(config)) for config in configs)
    lines += [
        "",
        "# 4. Publish into /DarkMatterAnomaly/ZllCleanScan_2024/<flavor>/.",
        quote_cmd(publish_cmd(args, configs)),
        "",
    ]
    script.write_text("\n".join(lines))
    script.chmod(0o755)


def run(cmd, dry_run=False):
    print("[CMD]", quote_cmd(cmd))
    if not dry_run:
        subprocess.check_call(cmd)


def main():
    ap = argparse.ArgumentParser(description="Run or prepare a Zll-cleaning parameter scan.")
    ap.add_argument(
        "--step",
        choices=["plan", "submit", "status", "check", "merge", "plot", "publish", "after-submit"],
        default="plan",
    )
    ap.add_argument("--nPoints", type=int, default=10)
    ap.add_argument("--seed", type=int, default=26099)
    ap.add_argument("--noDefaultPoint", action="store_true", help="Do not force the nominal f075dr040 point into the scan.")
    ap.add_argument("--fracMin", type=float, default=0.50, help="Minimum random muon/jet fraction threshold.")
    ap.add_argument("--fracMax", type=float, default=1.00, help="Maximum random muon/jet fraction threshold.")
    ap.add_argument("--drMin", type=float, default=0.25, help="Minimum random lepton-jet matching dR.")
    ap.add_argument("--drMax", type=float, default=0.55, help="Maximum random lepton-jet matching dR.")
    ap.add_argument("--baseConfig", default="configs/zll_cleaning_closure_2024.json")
    ap.add_argument("--configOutDir", default="configs/zll_cleaning_scan")
    ap.add_argument("--commandScript", default="guidescripts/zll_cleaning_scan_commands.sh")
    ap.add_argument("--skimBase", default="skims_zllscan")
    ap.add_argument("--plotBase", default="plots_zll_cleaning_scan/2024")
    ap.add_argument("--webBase", default="/afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCleanScan_2024")
    ap.add_argument("--era", default="2024")
    ap.add_argument("--filesPerJob", type=int, default=10)
    ap.add_argument("--maxFiles", type=int, default=0)
    ap.add_argument("--requestMemory", type=int, default=4096)
    ap.add_argument("--reuseFilelistsFromBase", default="", help="Existing skim base whose filelists should be reused instead of querying DAS.")
    ap.add_argument("--galleryWidth", type=int, default=250)
    ap.add_argument("--whiphtml", default=DEFAULT_WHIPHTML)
    ap.add_argument("--refreshIndexRoot", default=DEFAULT_INDEX_ROOT)
    ap.add_argument("--dirIndexer", default=DEFAULT_DIR_INDEXER)
    ap.add_argument("--indexTemplate", default=DEFAULT_INDEX_TEMPLATE)
    ap.add_argument("--dryRun", action="store_true")
    args = ap.parse_args()

    points, configs = build_scan_configs(args)

    if args.step == "plan":
        return
    if args.step in ("submit",):
        for point in points:
            run(submit_cmd(args, point), dry_run=args.dryRun)
        return
    if args.step in ("status", "check"):
        _, bad = print_scan_status(args, points, require_big=False)
        if args.step == "check" and bad:
            sys.exit(1)
        return
    if args.step == "after-submit":
        _, bad = print_scan_status(args, points, require_big=False)
        if bad:
            raise RuntimeError(
                "Scan production is incomplete or has failed inputs; refusing to merge/plot. "
                "Run the status command above, fix/release/resubmit the affected jobs, then rerun after-submit."
            )
    if args.step in ("merge", "after-submit"):
        for point in points:
            run(merge_cmd(args, point), dry_run=args.dryRun)
        if args.step == "merge":
            return
    if args.step == "after-submit":
        _, bad = print_scan_status(args, points, require_big=True)
        if bad:
            raise RuntimeError(
                "Merge did not produce all expected DY bigchunks; refusing to plot. "
                "Inspect tools/mergechunks.py output for skipped samples."
            )
    if args.step in ("plot", "after-submit"):
        for config in configs:
            run(plot_cmd(config), dry_run=args.dryRun)
        if args.step == "plot":
            return
    if args.step in ("publish", "after-submit"):
        run(publish_cmd(args, configs), dry_run=args.dryRun)


if __name__ == "__main__":
    main()

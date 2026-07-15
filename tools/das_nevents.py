#!/usr/bin/env python3
import argparse
import csv
import json
import shutil
import subprocess
from dataclasses import dataclass
from typing import Any, Dict, Iterator, List, Optional


@dataclass
class Row:
    process: str
    subprocess: str
    xsec_pb: Optional[float]
    dataset: str


def run_dasgoclient(query: str, instance: str = "prod/global") -> Any:
    """Run dasgoclient with --json and return parsed JSON."""
    if shutil.which("dasgoclient") is None:
        raise RuntimeError(
            "dasgoclient not found in PATH. On NAF try cmsenv, or source "
            "/cvmfs/cms.cern.ch/common/dasgoclient"
        )

    full_query = f"{query} instance={instance}" if "instance=" not in query else query
    cmd = ["dasgoclient", "--query", full_query, "--json"]

    try:
        out = subprocess.check_output(cmd, stderr=subprocess.STDOUT, text=True)
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"dasgoclient failed:\n  {full_query}\nOutput:\n{e.output}") from e

    try:
        return json.loads(out)
    except json.JSONDecodeError as e:
        raise RuntimeError(f"Failed to parse JSON for:\n  {full_query}\nRaw:\n{out[:2000]}") from e


def walk_json(obj: Any) -> Iterator[Any]:
    """Yield all nested JSON nodes."""
    yield obj
    if isinstance(obj, dict):
        for v in obj.values():
            yield from walk_json(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from walk_json(v)


def extract_summary_totals(das_json: Any) -> Dict[str, int]:
    """
    Sum any dicts anywhere in the response that contain nevents/nfiles/nlumis.
    This is robust against DAS JSON schema variations.
    """
    nevents = 0
    nfiles = 0
    nlumis = 0

    for node in walk_json(das_json):
        if isinstance(node, dict):
            if "nevents" in node:
                try:
                    nevents += int(node["nevents"] or 0)
                except Exception:
                    pass
            if "nfiles" in node:
                try:
                    nfiles += int(node["nfiles"] or 0)
                except Exception:
                    pass
            if "nlumis" in node:
                try:
                    nlumis += int(node["nlumis"] or 0)
                except Exception:
                    pass

    return {"nevents": nevents, "nfiles": nfiles, "nlumis": nlumis}


def dataset_exists(dataset: str, instance: str) -> bool:
    """Check whether DAS can see this dataset in a given instance."""
    j = run_dasgoclient(f"dataset dataset={dataset}", instance=instance)
    # If any node has key 'dataset', it's likely present
    return any(isinstance(n, dict) and "dataset" in n for n in walk_json(j))


def leff_fb(nevents: int, xsec_pb: Optional[float]) -> Optional[float]:
    if xsec_pb is None or xsec_pb <= 0:
        return None
    # 1 fb^-1 = 1000 pb^-1
    return nevents / (xsec_pb * 1000.0)


def read_input_table(path: str) -> List[Row]:
    """
    Read CSV/TSV with headers:
      process,subprocess,xsec_pb,dataset
    """
    rows: List[Row] = []
    with open(path, "r", newline="") as f:
        sample = f.read(4096)
        f.seek(0)
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
        reader = csv.DictReader(f, dialect=dialect)

        for i, rec in enumerate(reader, start=2):
            ds = (rec.get("dataset") or "").strip()
            if not ds:
                raise ValueError(f"Missing dataset in {path} line {i}")

            xsec_str = (rec.get("xsec_pb") or rec.get("xsec (pb)") or "").strip()
            xsec = float(xsec_str) if xsec_str else None

            rows.append(
                Row(
                    process=(rec.get("process") or "").strip(),
                    subprocess=(rec.get("subprocess") or "").strip(),
                    xsec_pb=xsec,
                    dataset=ds,
                )
            )
    return rows


def default_rows_from_your_message() -> List[Row]:
    return [
        Row("Z->NuNu", "Zto2Nu-2Jets_Bin-2J-PTNuNu-100to200", 100.2,
            "/Zto2Nu-2Jets_Bin-2J-PTNuNu-100to200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("Z->NuNu", "Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400", 13.76,
            "/Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("Z->NuNu", "Zto2Nu-2Jets_Bin-2J-PTNuNu-400to600", 0.775,
            "/Zto2Nu-2Jets_Bin-2J-PTNuNu-400to600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("Z->NuNu", "Zto2Nu-2Jets_Bin-2J-PTNuNu-600", 0.1304,
            "/Zto2Nu-2Jets_Bin-2J-PTNuNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),

        Row("W->LNu", "WtoLNu-2Jets_Bin-2J-PTLNu-200to400", 53.59,
            "/WtoLNu-2Jets_Bin-2J-PTLNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("W->LNu", "WtoLNu-2Jets_Bin-2J-PTLNu-400to600", 3.099,
            "/WtoLNu-2Jets_Bin-2J-PTLNu-400to600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("W->LNu", "WtoLNu-2Jets_Bin-2J-PTLNu-600", 0.5259,
            "/WtoLNu-2Jets_Bin-2J-PTLNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),

        Row("TTJets", "TTtoLNu2Q", 762.1,
            "/TTtoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("TTJets", "TTto2L2Nu-3Jets", 58.3,
            "/TTto2L2Nu-3Jets_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("TTJets", "TTto4Q-3Jets", 233.7,
            "/TTto4Q-3Jets_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),

        Row("QCD", "QCD-4Jets_Bin-HT-1000to1200", 890.3,
            "/QCD-4Jets_Bin-HT-1000to1200_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-100to200", 25310000.0,
            "/QCD-4Jets_Bin-HT-100to200_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-1200to1500", 384.8,
            "/QCD-4Jets_Bin-HT-1200to1500_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-1500to2000", 127.3,
            "/QCD-4Jets_Bin-HT-1500to2000_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-2000", 26.26,
            "/QCD-4Jets_Bin-HT-2000_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-200to400", 1960000.0,
            "/QCD-4Jets_Bin-HT-200to400_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-400to600", 97400.0,
            "/QCD-4Jets_Bin-HT-400to600_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-600to800", 13560.0,
            "/QCD-4Jets_Bin-HT-600to800_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-70to100", 58470000.0,
            "/QCD-4Jets_Bin-HT-70to100_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("QCD", "QCD-4Jets_Bin-HT-800to1000", 3010.0,
            "/QCD-4Jets_Bin-HT-800to1000_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),

        Row("DY", "DYto2L-2Jets_Bin-2J-MLL-50-PTLL-100to200", 50.601,
            "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-100to200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("DY", "DYto2L-2Jets_Bin-2J-MLL-50-PTLL-200to400", 6.9488,
            "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("DY", "DYto2L-2Jets_Bin-2J-MLL-50-PTLL-400to600", 0.391375,
            "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-400to600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
        Row("DY", "DYto2L-2Jets_Bin-2J-MLL-50-PTLL-600", 0.065852,
            "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"),
    ]


def main() -> int:
    ap = argparse.ArgumentParser(description="Query DAS (dbs via dasgoclient) for total nevents per dataset.")
    ap.add_argument("-i", "--input", help="CSV/TSV with headers: process,subprocess,xsec_pb,dataset. If omitted, uses embedded list.")
    ap.add_argument("-o", "--output", default="das_nevents_out.csv", help="Output CSV filename.")
    ap.add_argument("--instance", default="prod/global", help="DBS instance: prod/global (default) or prod/phys03 etc.")
    ap.add_argument("--no-leff", action="store_true", help="Do not compute effective luminosity column.")
    ap.add_argument("--debug-on-zero", action="store_true", help="If totals are zero, print a short excerpt of DAS JSON.")
    args = ap.parse_args()

    rows = read_input_table(args.input) if args.input else default_rows_from_your_message()

    out_rows: List[Dict[str, Any]] = []

    for r in rows:
        das_json = run_dasgoclient(f"summary dataset={r.dataset}", instance=args.instance)
        totals = extract_summary_totals(das_json)

        if totals["nevents"] == 0:
            exists = dataset_exists(r.dataset, instance=args.instance)
            if not exists:
                print(f"WARNING: dataset not found in instance={args.instance}: {r.dataset}")

            if args.debug_on_zero:
                print(f"\n[DEBUG] instance={args.instance} exists={exists} dataset={r.dataset}")
                print("[DEBUG] summary JSON snippet (first 2000 chars):")
                print(json.dumps(das_json, indent=2)[:2000])
                print()

        record: Dict[str, Any] = {
            "process": r.process,
            "subprocess": r.subprocess,
            "xsec_pb": "" if r.xsec_pb is None else r.xsec_pb,
            "dataset": r.dataset,
            "nevents": totals["nevents"],
            "nfiles": totals["nfiles"],
            "nlumis": totals["nlumis"],
        }
        if not args.no_leff:
            L = leff_fb(totals["nevents"], r.xsec_pb)
            record["leff_fb-1"] = "" if L is None else L

        out_rows.append(record)
        print(f"{r.subprocess or r.dataset}: nevents={totals['nevents']} nfiles={totals['nfiles']} nlumis={totals['nlumis']}")

    if out_rows:
        with open(args.output, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)

    print(f"\nWrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


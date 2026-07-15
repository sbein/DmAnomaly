#!/usr/bin/env python3
import argparse
import hashlib
import json
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

import numpy as np
import uproot

import samples

practice = False

def run(cmd):
    print("[CMD]", " ".join(cmd))
    subprocess.check_call(cmd)


def is_root_file(p: Path) -> bool:
    return p.is_file() and p.suffix == ".root"


def list_skim_roots(dirpath: Path):
    return sorted([p for p in dirpath.glob("skim_*.root") if is_root_file(p)])


def skim_event_status(p: Path):
    """Inspect one skim file without conflating empty and unreadable outputs."""
    try:
        with uproot.open(p) as f:
            if "tEvent" not in f:
                return {
                    "status": "missing_tree",
                    "n_entries": 0,
                    "n_branches": 0,
                    "error": "missing tEvent",
                }
            t = f["tEvent"]
            return {
                "status": "ok",
                "n_entries": int(t.num_entries),
                "n_branches": len(t.keys()),
                "error": "",
            }
    except Exception as exc:
        return {
            "status": "unreadable",
            "n_entries": 0,
            "n_branches": 0,
            "error": f"{type(exc).__name__}: {exc}",
        }


def skim_event_info(p: Path):
    """Return (n_entries, n_branches) for callers that only need counts."""
    status = skim_event_status(p)
    return status["n_entries"], status["n_branches"]


def skim_counter_entries(p: Path) -> int:
    """
    Return raw-event counter entries from a skim file.
    Missing/corrupt counters contribute zero and are reported by the caller.
    """
    try:
        with uproot.open(p) as f:
            if "tCounter" in f:
                return int(f["tCounter"].num_entries)
            if "tCount" in f:
                return int(f["tCount"].num_entries)
    except Exception:
        pass
    return 0


def skim_branch_names(p: Path):
    try:
        with uproot.open(p) as f:
            if "tEvent" not in f:
                return set()
            return set(f["tEvent"].keys())
    except Exception:
        return set()


def sort_roots_for_hadd(roots):
    """
    - Drop files with 0 entries in tEvent (these can poison hadd schema)
    - Sort so the first file has the richest schema:
        prefer more branches, then more entries.
    """
    infos = []
    n_empty = 0
    unreadable = []
    for p in roots:
        status = skim_event_status(p)
        nent = status["n_entries"]
        nbr = status["n_branches"]
        if status["status"] != "ok":
            unreadable.append({"path": p, **status})
            continue
        if nent <= 0:
            n_empty += 1
            continue
        infos.append((p, nent, nbr))

    # If all are empty, return empty list; caller can skip.
    if not infos:
        return [], n_empty, unreadable

    # Put "best schema" first
    infos.sort(key=lambda x: (-x[2], -x[1], str(x[0])))
    ordered = [x[0] for x in infos]
    return ordered, n_empty, unreadable


def summarize_branch_consistency(roots):
    """
    Return (canonical_branches, mismatched_files) for non-empty files.
    The canonical schema is taken from the richest non-empty file.
    """
    if not roots:
        return set(), []

    branch_sets = [(p, skim_branch_names(p)) for p in roots]
    branch_sets = [(p, b) for p, b in branch_sets if b]
    if not branch_sets:
        return set(), []

    branch_sets.sort(key=lambda item: (-len(item[1]), str(item[0])))
    canonical = branch_sets[0][1]
    mismatched = []
    for p, branches in branch_sets[1:]:
        if branches != canonical:
            mismatched.append(
                {
                    "path": p,
                    "missing": sorted(canonical - branches),
                    "extra": sorted(branches - canonical),
                }
            )
    return canonical, mismatched


def total_raw_counter_entries(roots):
    return sum(skim_counter_entries(p) for p in roots)


def split_region_suffix(tag: str):
    if "__" not in tag:
        return tag, "legacy"
    base, region = tag.rsplit("__", 1)
    return base, region


def process_group_for_primary(primary: str, year: str):
    aliases = {
        "Z#rightarrowNuNu": "Zto2Nu",
        "W#rightarrowLNu": "WtoLNu",
        "TTJets": "TTJets",
        "QCD": "QCD",
        "DY": "DY",
    }
    for process, primaries in samples.datasetsByYear.get(year, {}).items():
        if primary in primaries:
            return aliases.get(process, process)
    return primary.split("-", 1)[0]


def schema_hash(branches):
    payload = "\n".join(sorted(branches)).encode()
    return hashlib.sha256(payload).hexdigest()


def skim_file_record(path: Path):
    status = skim_event_status(path)
    n_entries = status["n_entries"]
    n_branches = status["n_branches"]
    branches = sorted(skim_branch_names(path))
    n_raw = skim_counter_entries(path)
    try:
        with uproot.open(path) as f:
            if "tMeta" in f and "nRaw" in f["tMeta"].keys():
                n_raw = int(f["tMeta"]["nRaw"].array(library="np")[0])
    except Exception:
        pass
    return {
        "path": str(path),
        "n_entries": int(n_entries),
        "n_branches": int(n_branches),
        "n_raw": int(n_raw),
        "read_status": status["status"],
        "read_error": status["error"],
        "schema_hash": schema_hash(branches) if branches else "",
    }


def print_unreadable_summary(unreadable, label):
    if not unreadable:
        return
    print(f"[WARN] Found {len(unreadable)} unreadable skim file(s) in {label}")
    for item in unreadable[:5]:
        print(f"       {item['path'].name}: {item['error']}")
    if len(unreadable) > 5:
        print(f"       ... and {len(unreadable) - 5} more")


def write_manifest(path: Path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"created_utc": datetime.now(timezone.utc).isoformat(), **payload}
    with open(path, "w") as fp:
        json.dump(payload, fp, indent=2, sort_keys=True)
        fp.write("\n")


def infer_primary_from_folder(folder_name: str, year: str) -> Optional[str]:
    """
    Handles both:
      - short folder: "TTtoLNu2Q_TuneCP5_..."
      - long folder:  "TTtoLNu2Q_TuneCP5_..._RunIII2024Summer24..._NANOAODSIM"
    """
    # If it's already a known key in samples.xsec_pb[year], just use it
    if year in samples.xsec_pb and folder_name in samples.xsec_pb[year]:
        return folder_name

    # Otherwise try to match it to safe_name(full_das_dataset) for any known dataset in samples.das_nanoaod[year]
    if year in samples.das_nanoaod:
        for prim, das in samples.das_nanoaod[year].items():
            # explain: your submitter used safe_name(das_dataset) sometimes
            safe = re.sub(r"[^A-Za-z0-9._+-]+", "_", das.strip("/").replace("/", "_"))
            safe = re.sub(r"_+", "_", safe).strip("_")
            if folder_name == safe:
                return prim

    return None


def is_data_folder(folder_name: str) -> bool:
    # data folders look like JetMET0_Run2024G-PromptReco-v1_NANOAOD etc
    return bool(re.match(r"^(JetMET|EGamma)\d+_Run20\d\d[A-Z]-", folder_name))


def parse_data_stream_run(folder_name: str):
    # "JetMET0_Run2024G-PromptReco-v1_NANOAOD" -> ("JetMET", "Run2024G")
    m = re.match(r"^(JetMET|EGamma)\d+_(Run20\d\d[A-Z])-", folder_name)
    if not m:
        return None, None
    stream = m.group(1)
    runperiod = m.group(2)
    return stream, runperiod


def add_weight_branch(infile: Path, xsec_pb: float, outtmp: Path, n_raw_override: Optional[int] = None):
    """
    Reads infile (already hadd'ed), computes N_raw from tCounter/tCount,
    writes a new file outtmp with tEvent including w_lumi1pb.
    """
    with uproot.open(infile) as f:
        # pick counter tree name
        if "tCounter" in f:
            tcnt = f["tCounter"]
        elif "tCount" in f:
            tcnt = f["tCount"]
        else:
            raise RuntimeError(f"No tCounter/tCount in {infile}")

        n_raw = int(tcnt.num_entries) if n_raw_override is None else int(n_raw_override)

        if "tEvent" not in f:
            raise RuntimeError(f"No tEvent in {infile}")
        tev = f["tEvent"]
        n_sel = int(tev.num_entries)

        w = float(xsec_pb) / float(n_raw) if n_raw > 0 else 0.0
        w_arr = np.full(n_sel, w, dtype="float32")

        # read all branches from tEvent
        arrays = tev.arrays(library="np")
        arrays["w_lumi1pb"] = w_arr

        # Collapse per-input-chunk metadata into one merged summary row.
        meta = None
        if "tMeta" in f:
            meta = summarize_meta(f["tMeta"].arrays(library="np"), n_raw=n_raw, xsec_pb=xsec_pb)

    with uproot.recreate(outtmp) as fout:
        # write counter unchanged (minimal)
        fout["tCounter"] = {"one": np.ones(n_raw, dtype="uint8")}  # robust counter
        fout["tEvent"] = arrays
        if meta is not None:
            fout["tMeta"] = meta

    print(f"[OK] {infile.name}: nRaw={n_raw} nSel={n_sel} xsec_pb={xsec_pb} w_lumi1pb={w:.6g}")


def summarize_meta(meta, n_raw: int, xsec_pb: float):
    """
    `hadd` concatenates one-row tMeta trees from every source chunk.
    Reduce those rows back to one merged summary before rewriting the file.
    """
    if not meta:
        return meta

    summed_fields = {
        "nAfterTrigger",
        "nAfterLumiMask",
        "nAfterEventFilters",
        "nAfterRegion",
        "nAfterDYClean",
        "nAfterCleanedJetIDVeto",
        "nAfterPreselection",
        "nFilesTotal",
        "nFilesProcessed",
        "nFilesFailed",
        "nFilesMissingBranches",
        "nFilesWithJetID",
        "nFilesWithoutJetID",
    }

    out = {}
    for name, values in meta.items():
        if name == "nRaw":
            out[name] = np.array([n_raw], dtype=values.dtype)
        elif name == "xsec_pb":
            out[name] = np.array([xsec_pb], dtype=values.dtype)
        elif name in summed_fields:
            out[name] = np.array([values.sum()], dtype=values.dtype)
        elif name == "schemaVersion":
            out[name] = np.array([values.max()], dtype=values.dtype)
        else:
            out[name] = values[:1]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", default="2024")
    ap.add_argument("--skimBase", default="skims")
    ap.add_argument("--doMC", action="store_true", default=True)
    ap.add_argument("--doData", action="store_true", default=True)
    ap.add_argument("--skipMC", action="store_true", help="Skip MC merging.")
    ap.add_argument("--skipData", action="store_true", help="Skip data merging.")
    ap.add_argument(
        "--onlyTagRegex",
        default="",
        help="Only merge smallchunk folders whose full folder tag matches this regex.",
    )
    args = ap.parse_args()

    year = str(args.year)
    base = Path(args.skimBase)
    do_mc = args.doMC and not args.skipMC
    do_data = args.doData and not args.skipData
    only_tag_regex = re.compile(args.onlyTagRegex) if args.onlyTagRegex else None

    small = base / "smallchunks"
    medium = base / "mediumchunks"
    big = base / "bigchunks"
    manifests = base / "manifests"
    medium.mkdir(parents=True, exist_ok=True)
    big.mkdir(parents=True, exist_ok=True)

    # -------------------
    # MC: smallchunks/* -> mediumchunks/<PRIMARY>.root (+weight) -> bigchunks/<GROUP>.root
    # -------------------
    mc_medium_files = []
    if do_mc:
        for d in sorted([p for p in small.iterdir() if p.is_dir()]):
            tag = d.name
            #if not 'elCleaned' in tag: continue
            if only_tag_regex and not only_tag_regex.search(tag):
                continue
            if is_data_folder(tag):
                continue  # skip data here
                
            base_tag, region = split_region_suffix(tag)
            legacy_base_tag = base_tag.replace('_elCleaned','').replace('_muCleaned','')
            print('bout to check out', legacy_base_tag)
            primary = infer_primary_from_folder(legacy_base_tag, year)
            if primary is None:
                print(f"[SKIP] Could not map tag to MC primary: {tag}")
                continue

            if year not in samples.xsec_pb or primary not in samples.xsec_pb[year]:
                print(f"[SKIP] No xsec for {primary} in samples.xsec_pb[{year}]")
                continue

            roots_all = list_skim_roots(d)
            if not roots_all:
                print(f"[SKIP] No skim_*.root in {d}")
                continue

            n_raw_total = total_raw_counter_entries(roots_all)
            source_records = [skim_file_record(path) for path in roots_all]
            
            # IMPORTANT: drop empty tEvent files + order so first file has richest schema
            roots, n_empty, unreadable = sort_roots_for_hadd(roots_all)
            print_unreadable_summary(unreadable, d.name)
            if not roots:
                print(
                    f"[SKIP] No mergeable skim files in {d} "
                    f"(empty={n_empty}, unreadable={len(unreadable)}, total={len(roots_all)})"
                )
                continue
            if n_empty > 0:
                print(f"[INFO] Dropped {n_empty}/{len(roots_all)} empty skim files in {d.name} to avoid hadd schema poisoning")
            if unreadable:
                print(f"[INFO] Dropped {len(unreadable)}/{len(roots_all)} unreadable skim files in {d.name}")

            canonical_branches, mismatches = summarize_branch_consistency(roots)
            if mismatches:
                print(f"[WARN] Found {len(mismatches)} schema-mismatched non-empty skim files in {d.name}")
                for item in mismatches[:10]:
                    print(
                        f"       {item['path'].name}: "
                        f"missing={item['missing']} extra={item['extra']}"
                    )
                if len(mismatches) > 10:
                    print(f"       ... and {len(mismatches) - 10} more")
            print(f"[INFO] Canonical non-empty schema for {d.name}: {len(canonical_branches)} branches")
            print(f"[INFO] Raw-event denominator from all chunks in {d.name}: {n_raw_total}")
            
            # hadd -> temp
            print('tag is', tag)
            tmp_hadd = medium / f"{tag}__haddtmp.root"
            out_med = medium / f"{tag}.root"
            print('out_med', out_med)
            
            # Ensure first file passed to hadd is the schema-rich one
            command = ["hadd", "-f", str(tmp_hadd)] + [str(r) for r in roots]
            print('first gonna do:', command)
            mc_medium_files.append(out_med)
            
            if practice:
                continue
            
            run(command)

            
            # Sanity check: ensure haddtmp tEvent has >1 branch (or at least the ones you expect)
            nent_tmp, nbr_tmp = skim_event_info(tmp_hadd)
            if nent_tmp <= 0 or nbr_tmp <= 2:
                print(f"[WARN] {tmp_hadd.name} looks suspicious after hadd: entries={nent_tmp}, branches={nbr_tmp}. "
                      f"This usually means schema poisoning still happened. First input was: {roots[0]}")
                # You can choose to continue or skip; I recommend skip to avoid propagating broken files:
                # continue
            
            # add weight -> final medium
            tmp_weight = medium / f"{tag}__weighted.root"
            add_weight_branch(
                tmp_hadd,
                float(samples.xsec_pb[year][primary]),
                tmp_weight,
                n_raw_override=n_raw_total,
            )
            
            

            # move into place
            tmp_hadd.unlink(missing_ok=True)
            if mc_medium_files[-1].exists():
                mc_medium_files[-1].unlink()
            tmp_weight.replace(mc_medium_files[-1])
            write_manifest(
                manifests / "medium" / f"{tag}.json",
                {
                    "kind": "mc_medium",
                    "tag": tag,
                    "region": region,
                    "primary": primary,
                    "output": str(mc_medium_files[-1]),
                    "n_raw_total": int(n_raw_total),
                    "n_selected_total": int(skim_event_info(mc_medium_files[-1])[0]),
                    "canonical_schema_hash": schema_hash(canonical_branches),
                    "dropped_empty_files": int(n_empty),
                    "dropped_unreadable_files": int(len(unreadable)),
                    "schema_mismatches": [
                        {
                            "path": str(item["path"]),
                            "missing": item["missing"],
                            "extra": item["extra"],
                        }
                        for item in mismatches
                    ],
                    "sources": source_records,
                },
            )



        # bigchunks grouping by "prefix left of first dash"
        groups = {}
        for f in mc_medium_files:
            base_stem, region = split_region_suffix(f.stem)
            legacy_stem = base_stem.replace('_elCleaned','').replace('_muCleaned','')
            primary = infer_primary_from_folder(legacy_stem, year)
            group = process_group_for_primary(primary, year) if primary else legacy_stem.split("-", 1)[0]
            groups.setdefault((group, region), []).append(f)
            
        print('groups', groups)
        for (group, region), files in sorted(groups.items()):
            out_big = big / f"{group}__{region}.root"
            command = ["hadd", "-f", str(out_big)] + [str(x) for x in sorted(files)]
            print('next gonna do:', command)            
            if not practice: run(command)
            print(f"[OK] bigchunk {group}: {out_big}")
            canonical_branches, mismatches = summarize_branch_consistency(files)
            write_manifest(
                manifests / "big" / f"{group}__{region}.json",
                {
                    "kind": "mc_big",
                    "group": group,
                    "region": region,
                    "output": str(out_big),
                    "n_selected_total": int(skim_event_info(out_big)[0]),
                    "canonical_schema_hash": schema_hash(canonical_branches),
                    "schema_mismatches": [
                        {
                            "path": str(item["path"]),
                            "missing": item["missing"],
                            "extra": item["extra"],
                        }
                        for item in mismatches
                    ],
                    "sources": [skim_file_record(path) for path in files],
                },
            )

    # -------------------
    # Data: smallchunks/* -> bigchunks/Data_<STREAM>_<RUN>.root
    # -------------------
    if do_data:
        data_groups = {}
        for d in sorted([p for p in small.iterdir() if p.is_dir()]):
            folder = d.name
            if only_tag_regex and not only_tag_regex.search(folder):
                continue
            if not is_data_folder(folder):
                continue

            stream, runperiod = parse_data_stream_run(folder)
            if stream is None:
                print(f"[SKIP] Could not parse data folder: {folder}")
                continue

            roots = list_skim_roots(d)
            if not roots:
                continue

            roots_ordered, n_empty, unreadable = sort_roots_for_hadd(roots)
            print_unreadable_summary(unreadable, d.name)
            if not roots_ordered:
                print(
                    f"[SKIP] No mergeable data skim files in {d} "
                    f"(empty={n_empty}, unreadable={len(unreadable)}, total={len(roots)})"
                )
                continue
            if n_empty > 0:
                print(f"[INFO] Dropped {n_empty}/{len(roots)} empty data skim files in {d.name} to avoid hadd schema poisoning")
            if unreadable:
                print(f"[INFO] Dropped {len(unreadable)}/{len(roots)} unreadable data skim files in {d.name}")

            canonical_branches, mismatches = summarize_branch_consistency(roots_ordered)
            if mismatches:
                print(f"[WARN] Found {len(mismatches)} schema-mismatched non-empty data skim files in {d.name}")
                for item in mismatches[:10]:
                    print(
                        f"       {item['path'].name}: "
                        f"missing={item['missing']} extra={item['extra']}"
                    )
                if len(mismatches) > 10:
                    print(f"       ... and {len(mismatches) - 10} more")
            print(f"[INFO] Canonical non-empty schema for {d.name}: {len(canonical_branches)} branches")

            _, region = split_region_suffix(folder)
            key = (stream, runperiod, region)
            data_groups.setdefault(key, []).extend(roots_ordered)

        for (stream, runperiod, region), roots in sorted(data_groups.items()):
            out_big = big / f"Data_{stream}_{runperiod}__{region}.root"
            roots_ordered, n_empty, unreadable = sort_roots_for_hadd(roots)
            print_unreadable_summary(unreadable, f"{stream}_{runperiod}__{region}")
            if not roots_ordered:
                print(
                    f"[SKIP] No mergeable grouped data skim files for {stream} {runperiod} {region} "
                    f"(empty={n_empty}, unreadable={len(unreadable)}, total={len(roots)})"
                )
                continue
            command = ["hadd", "-f", str(out_big)] + [str(r) for r in roots_ordered]
            print('finally doing data', command)
            run(command)
            print(f"[OK] data bigchunk {stream} {runperiod}: {out_big}")
            canonical_branches, mismatches = summarize_branch_consistency(roots_ordered)
            write_manifest(
                manifests / "big" / f"Data_{stream}_{runperiod}__{region}.json",
                {
                    "kind": "data_big",
                    "stream": stream,
                    "runperiod": runperiod,
                    "region": region,
                    "output": str(out_big),
                    "n_selected_total": int(skim_event_info(out_big)[0]),
                    "canonical_schema_hash": schema_hash(canonical_branches),
                    "dropped_empty_files": int(n_empty),
                    "dropped_unreadable_files": int(len(unreadable)),
                    "schema_mismatches": [
                        {
                            "path": str(item["path"]),
                            "missing": item["missing"],
                            "extra": item["extra"],
                        }
                        for item in mismatches
                    ],
                    "sources": [skim_file_record(path) for path in roots_ordered],
                },
            )


if __name__ == "__main__":
    main()

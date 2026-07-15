#!/usr/bin/env python3
"""
Export compact Z(ll cleaned) and Z(nunu) closure trees for ML follow-up studies.

The output contains two trees, DY and ZToNuNu, with a common SR-like feature
schema and an event_weight branch matching the normalization used by the
closure plots.
"""

import argparse
import glob
import json
import os
from pathlib import Path

import numpy as np
import uproot


FEATURE_BRANCHES = [
    "run",
    "luminosityBlock",
    "event",
    "nJet",
    "nJetSelected",
    "hardMET_pt",
    "hardMET_phi",
    "MHT_pt",
    "MHT_phi",
    "HT",
    "HT5",
    "HT_over_hardMET",
    "HT5_over_HT",
    "recoil_pt",
    "recoil_phi",
    "hardRecoil_pt",
    "hardRecoil_phi",
    "TradMET_pt",
    "TradMET_phi",
    "hardMET_minus_TradMET",
    "MinMT",
    "MinMT_MET",
    "MinMT_hardMET",
    "MinMT_rawJets_MET",
    "MinMT_rawJets_hardMET",
    "genBosonPt",
    "genBinVar",
    "genHT",
    "genZpt",
    "Jet1_pt",
    "Jet1_eta",
    "Jet1_phi",
    "Jet1_dphi",
    "Jet2_pt",
    "Jet2_eta",
    "Jet2_phi",
    "Jet2_dphi",
    "Jet3_pt",
    "Jet3_eta",
    "Jet3_phi",
    "Jet3_dphi",
    "Jet4_pt",
    "Jet4_eta",
    "Jet4_phi",
    "Jet4_dphi",
    "w_lumi1pb",
]

INTEGER_BRANCHES = {
    "run",
    "luminosityBlock",
    "event",
    "nJet",
    "nJetSelected",
}


def load_config(path):
    with open(path) as fp:
        return json.load(fp)


def expand_paths(paths):
    out = []
    for item in paths:
        matches = sorted(glob.glob(item))
        out.extend(matches if matches else [item])
    return out


def tree_from_path(path, tree_name):
    root_file = uproot.open(path)
    return root_file, root_file[tree_name]


def common_existing_branches(paths_by_tree, tree_name, requested):
    available_by_tree = {}
    for label, paths in paths_by_tree.items():
        if len(paths) != 1:
            raise RuntimeError(f"{label}: expected one merged input file, got {len(paths)}")
        root_file, tree = tree_from_path(paths[0], tree_name)
        try:
            available_by_tree[label] = set(tree.keys())
        finally:
            root_file.close()
    common = set.intersection(*available_by_tree.values())
    missing = {label: sorted(set(requested) - branches) for label, branches in available_by_tree.items()}
    selected = [name for name in requested if name in common]
    return selected, missing


def sum_lumi_weight(path, tree_name, lumi_pb, step_size, max_entries):
    total = 0.0
    entries = 0
    with uproot.open(path) as root_file:
        tree = root_file[tree_name]
        entry_stop = min(max_entries, tree.num_entries) if max_entries is not None else None
        for arrays in tree.iterate(["w_lumi1pb"], library="np", step_size=step_size, entry_stop=entry_stop):
            weight = arrays["w_lumi1pb"].astype("float64") * lumi_pb
            total += float(weight.sum())
            entries += len(weight)
    return total, entries


def cast_feature(name, values):
    if name == "event":
        return values.astype("uint64", copy=False)
    if name in INTEGER_BRANCHES:
        return values.astype("int32", copy=False)
    return values.astype("float32", copy=False)


def make_output_arrays(arrays, branches, lumi_pb, sample_norm, sample_id):
    n = len(next(iter(arrays.values()))) if arrays else 0
    out = {name: cast_feature(name, arrays[name]) for name in branches}
    lumi_weight = arrays["w_lumi1pb"].astype("float64") * lumi_pb
    out["lumi_weight"] = lumi_weight
    out["sample_norm"] = np.full(n, float(sample_norm), dtype="float64")
    out["event_weight"] = lumi_weight * float(sample_norm)
    out["sample_id"] = np.full(n, int(sample_id), dtype="int32")
    return out


def extend_tree(output_file, tree_name, arrays, state):
    if tree_name not in state:
        output_file[tree_name] = arrays
        state.add(tree_name)
    else:
        output_file[tree_name].extend(arrays)


def export_tree(
    output_file,
    output_tree_name,
    input_path,
    tree_name,
    branches,
    lumi_pb,
    sample_norm,
    sample_id,
    step_size,
    max_entries,
    state,
):
    written = 0
    with uproot.open(input_path) as root_file:
        tree = root_file[tree_name]
        entry_stop = min(max_entries, tree.num_entries) if max_entries is not None else None
        for arrays in tree.iterate(branches, library="np", step_size=step_size, entry_stop=entry_stop):
            out_arrays = make_output_arrays(arrays, branches, lumi_pb, sample_norm, sample_id)
            extend_tree(output_file, output_tree_name, out_arrays, state)
            written += len(out_arrays["event_weight"])
            if written and written % 5_000_000 < len(out_arrays["event_weight"]):
                print(f"[INFO] {output_tree_name}: wrote {written} entries")
    print(f"[OK] {output_tree_name}: wrote {written} entries")
    return written


def main():
    parser = argparse.ArgumentParser(description="Export compact Zll closure ML trees.")
    parser.add_argument("--config", default="configs/zll_cleaning_closure_2024.json")
    parser.add_argument("--output", default="training_samples/zll_closure_inputs_2024_flav1loosemu.root")
    parser.add_argument("--treeName", default=None, help="Input tree name; defaults to config tree_name.")
    parser.add_argument("--stepSize", default="250 MB")
    parser.add_argument("--maxEntries", type=int, default=None, help="Optional per-sample entry cap for smoke tests.")
    args = parser.parse_args()

    config = load_config(args.config)
    tree_name = args.treeName or config.get("tree_name", "tEvent")
    lumi_pb = float(config["lumi_fb"]) * 1000.0
    if config.get("selection", "1") != "1":
        raise RuntimeError("This compact exporter currently expects config selection == '1'.")

    target_paths = expand_paths(config["target"]["files"])
    proxy_paths = expand_paths(config["proxy"]["files"])
    paths_by_tree = {"DY": proxy_paths, "ZToNuNu": target_paths}
    branches, missing = common_existing_branches(paths_by_tree, tree_name, FEATURE_BRANCHES)
    if "w_lumi1pb" not in branches:
        raise RuntimeError("Input files must contain w_lumi1pb.")

    target_sum, target_entries = sum_lumi_weight(target_paths[0], tree_name, lumi_pb, args.stepSize, args.maxEntries)
    proxy_sum, proxy_entries = sum_lumi_weight(proxy_paths[0], tree_name, lumi_pb, args.stepSize, args.maxEntries)
    proxy_scale = target_sum / proxy_sum if proxy_sum > 0.0 else 0.0
    print(f"[INFO] ZToNuNu lumi-weight sum={target_sum:.8g} entries={target_entries}")
    print(f"[INFO] DY lumi-weight sum={proxy_sum:.8g} entries={proxy_entries}")
    print(f"[INFO] DY event_weight includes global proxy scale={proxy_scale:.8g}")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp_output = output.with_name(f"{output.stem}.tmp{output.suffix}")
    metadata_path = output.with_suffix(".json")
    tmp_metadata_path = metadata_path.with_name(f"{metadata_path.stem}.tmp{metadata_path.suffix}")
    lock_path = output.with_suffix(f"{output.suffix}.lock")
    try:
        lock_fd = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError as exc:
        raise RuntimeError(f"Refusing to run because lock file exists: {lock_path}") from exc

    try:
        with os.fdopen(lock_fd, "w") as fp:
            fp.write(str(os.getpid()) + "\n")

        state = set()
        tmp_output.unlink(missing_ok=True)
        tmp_metadata_path.unlink(missing_ok=True)
        with uproot.recreate(tmp_output, compression=uproot.ZLIB(4)) as output_file:
            dy_written = export_tree(
                output_file,
                "DY",
                proxy_paths[0],
                tree_name,
                branches,
                lumi_pb,
                proxy_scale,
                0,
                args.stepSize,
                args.maxEntries,
                state,
            )
            z_written = export_tree(
                output_file,
                "ZToNuNu",
                target_paths[0],
                tree_name,
                branches,
                lumi_pb,
                1.0,
                1,
                args.stepSize,
                args.maxEntries,
                state,
            )

        metadata = {
            "config": args.config,
            "output": str(output),
            "tree_name": tree_name,
            "trees": {"DY": dy_written, "ZToNuNu": z_written},
            "lumi_fb": float(config["lumi_fb"]),
            "lumi_pb": lumi_pb,
            "target_lumi_weight_sum": target_sum,
            "proxy_lumi_weight_sum": proxy_sum,
            "proxy_scale": proxy_scale,
            "event_weight_definition": {
                "DY": "w_lumi1pb * lumi_fb * 1000 * proxy_scale",
                "ZToNuNu": "w_lumi1pb * lumi_fb * 1000",
            },
            "branches": branches + ["lumi_weight", "sample_norm", "event_weight", "sample_id"],
            "missing_requested_branches": missing,
            "source_files": {"DY": proxy_paths, "ZToNuNu": target_paths},
            "max_entries_per_sample": args.maxEntries,
        }
        with open(tmp_metadata_path, "w") as fp:
            json.dump(metadata, fp, indent=2, sort_keys=True)
            fp.write("\n")
        tmp_output.replace(output)
        tmp_metadata_path.replace(metadata_path)
        print(f"[DONE] Wrote {output}")
        print(f"[DONE] Wrote {metadata_path}")
    finally:
        lock_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Score Z(ll cleaned)->Z(nunu) closure scan points with fast uproot histograms."""

import argparse
import csv
import glob
import json
import math
from pathlib import Path

import numpy as np
import uproot


DEFAULT_SCORE_VARIABLES = [
    "hardMET_pt",
    "HT",
    "nJetSelected",
    "Jet3_eta",
    "Jet4_eta",
]


def load_json(path):
    with open(path) as fp:
        return json.load(fp)


def scan_configs(config_dir, configs):
    paths = [Path(path) for path in configs]
    if config_dir:
        paths.extend(sorted(Path(config_dir).glob("zll_cleaning_closure_*.json")))
    deduped = []
    seen = set()
    for path in paths:
        key = str(path)
        if key not in seen:
            seen.add(key)
            deduped.append(path)
    return deduped


def point_from_config(path, config):
    point = config.get("scan_point", {})
    return {
        "tag": point.get("tag", Path(path).stem.replace("zll_cleaning_closure_", "")),
        "dy_jet_lepton_fraction_min": point.get("dy_jet_lepton_fraction_min", ""),
        "dy_jet_dr_kill": point.get("dy_jet_dr_kill", ""),
    }


def expand_paths(paths):
    out = []
    for item in paths:
        matches = sorted(glob.glob(item))
        out.extend(matches if matches else [item])
    return out


def variable_edges(variable):
    if "edges" in variable:
        return np.asarray([float(edge) for edge in variable["edges"]], dtype="float64")
    nbins = int(variable["nbins"])
    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])
    return np.linspace(xmin, xmax, nbins + 1, dtype="float64")


def expr_candidates(variable):
    out = []
    if "expr" in variable:
        out.append(variable["expr"])
    out.append(variable["name"])
    out.extend(variable.get("fallback_exprs", []))
    deduped = []
    for item in out:
        if item not in deduped:
            deduped.append(item)
    return deduped


def pick_branch(files, tree_name, variable):
    for expr in expr_candidates(variable):
        if not expr.replace("_", "").replace(".", "").isalnum():
            continue
        for path in files:
            with uproot.open(path) as root_file:
                if tree_name in root_file and expr in root_file[tree_name].keys():
                    return expr
    return None


def lumi_pb(config):
    return float(config["lumi_fb"]) * 1000.0


HIST_CACHE = {}


def fill_hist(values, weights, edges):
    hist = np.zeros(len(edges) - 1, dtype="float64")
    err2 = np.zeros(len(edges) - 1, dtype="float64")
    values = np.asarray(values, dtype="float64")
    weights = np.asarray(weights, dtype="float64")
    finite = np.isfinite(values) & np.isfinite(weights)
    values = values[finite]
    weights = weights[finite]
    if len(values) == 0:
        return hist, err2
    bins = np.searchsorted(edges, values, side="right") - 1
    bins = np.clip(bins, 0, len(edges) - 2)
    np.add.at(hist, bins, weights)
    np.add.at(err2, bins, weights * weights)
    return hist, err2


def make_hist(files, tree_name, branch, edges, lumi):
    key = (tuple(files), tree_name, branch, tuple(edges), float(lumi))
    if key in HIST_CACHE:
        return HIST_CACHE[key]
    hist = np.zeros(len(edges) - 1, dtype="float64")
    err2 = np.zeros(len(edges) - 1, dtype="float64")
    for path in files:
        with uproot.open(path) as root_file:
            if tree_name not in root_file:
                continue
            tree = root_file[tree_name]
            keys = set(tree.keys())
            if branch not in keys:
                continue
            needed = [branch]
            if "w_lumi1pb" in keys:
                needed.append("w_lumi1pb")
            arrays = tree.arrays(needed, library="np")
            values = arrays[branch]
            if "w_lumi1pb" in arrays:
                weights = arrays["w_lumi1pb"] * lumi
            else:
                weights = np.ones_like(values, dtype="float64")
            h, e2 = fill_hist(values, weights, edges)
            hist += h
            err2 += e2
    HIST_CACHE[key] = (hist, err2)
    return hist, err2


def hist_metrics(target, target_err2, proxy, proxy_err2):
    chi2 = 0.0
    ndf = 0
    sum_abs_frac = 0.0
    n_frac = 0
    max_abs_frac = 0.0
    for t, te2, p, pe2 in zip(target, target_err2, proxy, proxy_err2):
        denom = te2 + pe2
        if denom <= 0:
            if t == 0 and p == 0:
                continue
            denom = max(abs(t) + abs(p), 1.0)
        chi2 += (p - t) ** 2 / denom
        ndf += 1
        if t > 0:
            abs_frac = abs(p / t - 1.0)
            sum_abs_frac += abs_frac
            max_abs_frac = max(max_abs_frac, abs_frac)
            n_frac += 1
    return {
        "chi2": chi2,
        "ndf": ndf,
        "chi2_ndf": chi2 / ndf if ndf else math.inf,
        "mean_abs_frac": sum_abs_frac / n_frac if n_frac else math.inf,
        "max_abs_frac": max_abs_frac if n_frac else math.inf,
        "target_total": float(np.sum(target)),
        "proxy_total": float(np.sum(proxy)),
    }


def score_config(path, score_variables):
    config = load_json(path)
    point = point_from_config(path, config)
    tree_name = config.get("tree_name", "tEvent")
    target_files = expand_paths(config["target"]["files"])
    proxy_files = expand_paths(config["proxy"]["files"])
    variables = {var["name"]: var for var in config["variables"]}
    norm_var = dict(config["normalization"])
    norm_var.setdefault("expr", norm_var["name"])
    norm_edges = variable_edges(norm_var)
    norm_branch = pick_branch(target_files, tree_name, norm_var)
    if norm_branch is None:
        raise RuntimeError(f"No normalization branch found for {path}")
    target_norm, _ = make_hist(target_files, tree_name, norm_branch, norm_edges, lumi_pb(config))
    proxy_norm, proxy_norm_err2 = make_hist(proxy_files, tree_name, norm_branch, norm_edges, lumi_pb(config))
    target_total = float(np.sum(target_norm))
    proxy_total = float(np.sum(proxy_norm))
    scale = target_total / proxy_total if proxy_total > 0 else 0.0

    rows = []
    for name in score_variables:
        variable = variables.get(name)
        if variable is None:
            continue
        target_branch = pick_branch(target_files, tree_name, variable)
        proxy_branch = pick_branch(proxy_files, tree_name, variable)
        if target_branch is None or proxy_branch is None:
            continue
        if target_branch != proxy_branch:
            continue
        edges = variable_edges(variable)
        target_hist, target_err2 = make_hist(target_files, tree_name, target_branch, edges, lumi_pb(config))
        proxy_hist, proxy_err2 = make_hist(proxy_files, tree_name, proxy_branch, edges, lumi_pb(config))
        proxy_hist = proxy_hist * scale
        proxy_err2 = proxy_err2 * scale * scale
        rows.append(
            {
                **point,
                "config": str(path),
                "variable": name,
                "proxy_scale": scale,
                **hist_metrics(target_hist, target_err2, proxy_hist, proxy_err2),
            }
        )

    ndf_sum = sum(int(row["ndf"]) for row in rows)
    summary = {
        **point,
        "config": str(path),
        "variable": "__summary__",
        "proxy_scale": scale,
        "chi2": sum(float(row["chi2"]) for row in rows),
        "ndf": ndf_sum,
        "chi2_ndf": sum(float(row["chi2"]) for row in rows) / ndf_sum if ndf_sum else math.inf,
        "mean_abs_frac": (
            sum(float(row["mean_abs_frac"]) for row in rows) / len(rows)
            if rows
            else math.inf
        ),
        "max_abs_frac": max((float(row["max_abs_frac"]) for row in rows), default=math.inf),
        "target_total": target_total,
        "proxy_total": proxy_total * scale,
    }
    return [summary] + rows


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "tag",
        "dy_jet_lepton_fraction_min",
        "dy_jet_dr_kill",
        "variable",
        "chi2_ndf",
        "chi2",
        "ndf",
        "mean_abs_frac",
        "max_abs_frac",
        "proxy_scale",
        "target_total",
        "proxy_total",
        "config",
    ]
    with open(path, "w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description="Fast score cleaned-DY closure scan configs.")
    ap.add_argument("--configDir", default="configs/zll_cleaning_scan")
    ap.add_argument("--config", action="append", default=[])
    ap.add_argument("--outCsv", default="scan_summaries/zll_cleaning_scan_scores.csv")
    ap.add_argument("--scoreVariables", default=",".join(DEFAULT_SCORE_VARIABLES))
    ap.add_argument("--top", type=int, default=12)
    args = ap.parse_args()

    configs = scan_configs(args.configDir, args.config)
    if not configs:
        raise RuntimeError("No scan configs found")
    score_variables = [item.strip() for item in args.scoreVariables.split(",") if item.strip()]
    rows = []
    for config in configs:
        print(f"[INFO] Scoring {config}", flush=True)
        rows.extend(score_config(config, score_variables))
    write_csv(Path(args.outCsv), rows)
    summaries = [row for row in rows if row["variable"] == "__summary__"]
    summaries.sort(key=lambda row: float(row["chi2_ndf"]))
    print(f"[DONE] Wrote {len(rows)} row(s) to {args.outCsv}", flush=True)
    print("[TOP]", flush=True)
    for row in summaries[: args.top]:
        print(
            f"{row['tag']:>9}  chi2/ndf={float(row['chi2_ndf']):8.3f}  "
            f"mean|frac|={float(row['mean_abs_frac']):6.3f}  "
            f"frac={row['dy_jet_lepton_fraction_min']}  dR={row['dy_jet_dr_kill']}",
            flush=True,
        )


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
import argparse
import csv
import json
import math
import re
from array import array
from pathlib import Path

import ROOT


ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

TOKEN_RE = re.compile(r"[A-Za-z_]\w*")
ROOT_NAMES = {
    "abs", "sqrt", "log", "log10", "exp", "sin", "cos", "tan", "asin",
    "acos", "atan", "atan2", "pow", "min", "max", "TMath", "Min", "Max",
    "DeltaPhi", "pi", "Pi",
}


def load_json(path):
    with open(path) as fp:
        return json.load(fp)


def expand(paths):
    out = []
    for item in paths:
        if any(ch in item for ch in "*?["):
            out.extend(str(path) for path in sorted(Path().glob(item)))
        elif Path(item).exists():
            out.append(str(item))
        else:
            out.append(item)
    return out


def make_chain(files, tree_name="tEvent"):
    chain = ROOT.TChain(tree_name)
    for path in expand(files):
        chain.Add(path)
    return chain


def branches(chain):
    return {branch.GetName() for branch in chain.GetListOfBranches()}


def required(expr):
    return {token for token in TOKEN_RE.findall(expr) if token not in ROOT_NAMES}


def has_expr(chain, expr):
    available = branches(chain)
    return all(token in available for token in required(expr))


def expr_candidates(variable):
    candidates = []
    if "expr" in variable:
        candidates.append(variable["expr"])
    candidates.append(variable["name"])
    candidates.extend(variable.get("fallback_exprs", []))
    out = []
    for expr in candidates:
        if expr not in out:
            out.append(expr)
    return out


def common_expr(target_chain, proxy_chain, variable):
    for expr in expr_candidates(variable):
        if has_expr(target_chain, expr) and has_expr(proxy_chain, expr):
            return expr
    return None


def edges(variable):
    if "edges" in variable:
        return [float(edge) for edge in variable["edges"]]
    nbins = int(variable.get("nbins", 24))
    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])
    return [xmin + idx * (xmax - xmin) / nbins for idx in range(nbins + 1)]


def fold_flow(hist):
    nbins = hist.GetNbinsX()
    under = hist.GetBinContent(0)
    under_err = hist.GetBinError(0)
    over = hist.GetBinContent(nbins + 1)
    over_err = hist.GetBinError(nbins + 1)
    hist.SetBinContent(1, hist.GetBinContent(1) + under)
    hist.SetBinError(1, math.hypot(hist.GetBinError(1), under_err))
    hist.SetBinContent(nbins, hist.GetBinContent(nbins) + over)
    hist.SetBinError(nbins, math.hypot(hist.GetBinError(nbins), over_err))
    hist.SetBinContent(0, 0.0)
    hist.SetBinError(0, 0.0)
    hist.SetBinContent(nbins + 1, 0.0)
    hist.SetBinError(nbins + 1, 0.0)


def make_hist(chain, expr, variable, weight, selection, name):
    hist_edges = edges(variable)
    hist = ROOT.TH1D(name, "", len(hist_edges) - 1, array("d", hist_edges))
    hist.Sumw2()
    n_drawn = chain.Draw(
        f"{expr}>>{hist.GetName()}",
        f"({selection})*({weight})",
        "goff",
    )
    hist.SetDirectory(0)
    fold_flow(hist)
    return hist, int(n_drawn)


def metric(target_hist, proxy_hist):
    abs_fracs = []
    signed_fracs = []
    centers = []
    chi2 = 0.0
    ndf = 0
    for ibin in range(1, target_hist.GetNbinsX() + 1):
        target = target_hist.GetBinContent(ibin)
        proxy = proxy_hist.GetBinContent(ibin)
        if target <= 0:
            continue
        diff = (proxy - target) / target
        abs_fracs.append(abs(diff))
        signed_fracs.append(diff)
        centers.append(target_hist.GetBinCenter(ibin))
        err2 = target_hist.GetBinError(ibin) ** 2 + proxy_hist.GetBinError(ibin) ** 2
        if err2 > 0:
            chi2 += (proxy - target) ** 2 / err2
            ndf += 1
    slope = 0.0
    if len(centers) >= 2:
        x_mean = sum(centers) / len(centers)
        y_mean = sum(signed_fracs) / len(signed_fracs)
        denom = sum((x - x_mean) ** 2 for x in centers)
        if denom > 0:
            slope = sum((x - x_mean) * (y - y_mean) for x, y in zip(centers, signed_fracs)) / denom
    return {
        "nbins_used": len(abs_fracs),
        "mean_abs_frac": sum(abs_fracs) / len(abs_fracs) if abs_fracs else 0.0,
        "max_abs_frac": max(abs_fracs) if abs_fracs else 0.0,
        "signed_first": signed_fracs[0] if signed_fracs else 0.0,
        "signed_last": signed_fracs[-1] if signed_fracs else 0.0,
        "signed_slope_per_unit": slope,
        "chi2_ndf": chi2 / max(ndf, 1),
    }


def diagnostic_variables(config):
    base = [
        {
            "name": "genBosonPt",
            "title": "gen V pT",
            "edges": [40, 70, 100, 150, 200, 250, 300, 400, 600, 900, 1400],
        },
        {
            "name": "genBinVar",
            "title": "gen bin variable",
            "edges": [40, 70, 100, 150, 200, 250, 300, 400, 600, 900, 1400],
        },
    ]
    seen = set()
    out = []
    for variable in base + config.get("variables", []):
        if variable["name"] in seen:
            continue
        out.append(variable)
        seen.add(variable["name"])
    return out


def main():
    parser = argparse.ArgumentParser(description="PyROOT shape scorer for Z(ll cleaned)->Z(nunu) closure.")
    parser.add_argument("--config", default="configs/zll_cleaning_closure_2024.json")
    parser.add_argument("--output", default="scan_summaries/zll_closure_pyroot_scores.csv")
    parser.add_argument("--only", action="append", default=[], help="Restrict to named variables.")
    args = parser.parse_args()

    config = load_json(args.config)
    target_chain = make_chain(config["target"]["files"], config.get("tree_name", "tEvent"))
    proxy_chain = make_chain(config["proxy"]["files"], config.get("tree_name", "tEvent"))
    lumi_pb = float(config["lumi_fb"]) * 1000.0
    target_weight = config["target"].get("weight", f"w_lumi1pb*{lumi_pb}")
    proxy_weight = config["proxy"].get("weight", f"w_lumi1pb*{lumi_pb}")
    selection = config.get("selection", "1")

    norm_variable = dict(config["normalization"])
    norm_variable.setdefault("expr", norm_variable.get("name"))
    norm_expr = common_expr(target_chain, proxy_chain, norm_variable)
    if not norm_expr:
        raise RuntimeError("No common normalization expression")
    target_norm, _ = make_hist(target_chain, norm_expr, norm_variable, target_weight, selection, "h_norm_target")
    proxy_norm, _ = make_hist(proxy_chain, norm_expr, norm_variable, proxy_weight, selection, "h_norm_proxy")
    target_total = target_norm.Integral(1, target_norm.GetNbinsX())
    proxy_total = proxy_norm.Integral(1, proxy_norm.GetNbinsX())
    proxy_scale = target_total / proxy_total if proxy_total > 0 else 0.0
    print(
        f"[INFO] {Path(args.config).name}: norm={norm_expr} "
        f"target={target_total:.6g} proxy={proxy_total:.6g} scale={proxy_scale:.6g}"
    )

    wanted = set(args.only)
    rows = []
    for variable in diagnostic_variables(config):
        if wanted and variable["name"] not in wanted:
            continue
        expr = common_expr(target_chain, proxy_chain, variable)
        if not expr:
            print(f"[SKIP] {variable['name']}: no common expression")
            continue
        target_hist, target_drawn = make_hist(
            target_chain, expr, variable, target_weight, selection, f"h_target_{variable['name']}"
        )
        proxy_hist, proxy_drawn = make_hist(
            proxy_chain, expr, variable, proxy_weight, selection, f"h_proxy_{variable['name']}"
        )
        proxy_raw = proxy_hist.Integral(1, proxy_hist.GetNbinsX())
        proxy_hist.Scale(proxy_scale)
        row = {
            "config": args.config,
            "variable": variable["name"],
            "expr": expr,
            "target_integral": target_hist.Integral(1, target_hist.GetNbinsX()),
            "proxy_integral_raw": proxy_raw,
            "proxy_integral_scaled": proxy_hist.Integral(1, proxy_hist.GetNbinsX()),
            "proxy_scale": proxy_scale,
            "target_draw_entries": target_drawn,
            "proxy_draw_entries": proxy_drawn,
        }
        row.update(metric(target_hist, proxy_hist))
        rows.append(row)
        print(
            f"[SCORE] {variable['name']:<24} "
            f"mean|frac|={row['mean_abs_frac']:.3f} max={row['max_abs_frac']:.3f} "
            f"chi2/ndf={row['chi2_ndf']:.2f} first={row['signed_first']:+.3f} last={row['signed_last']:+.3f}"
        )

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0].keys()) if rows else ["config", "variable"]
    with open(output, "w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"[DONE] wrote {output}")


if __name__ == "__main__":
    main()

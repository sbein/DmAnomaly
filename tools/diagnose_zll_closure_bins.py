#!/usr/bin/env python3
import argparse
import csv
import glob
import math
from array import array
from pathlib import Path

import ROOT


ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

DEFAULT_BINS = [
    ("100to200", "100to200", "100to200"),
    ("200to400", "200to400", "200to400"),
    ("400to600", "400to600", "400to600"),
    ("600", "600", "600"),
]

VARIABLES = {
    "hardMET_pt": [250, 300, 350, 400, 500, 650, 850, 1200],
    "HT": [100, 200, 400, 600, 800, 1000, 1300, 1700, 2200],
    "HT5": [100, 200, 400, 600, 800, 1000, 1300, 1700, 2500],
    "genHT": [0, 100, 200, 400, 600, 800, 1000, 1300, 1700, 2500],
    "nJetSelected": list(range(0, 13)),
    "Jet1_pt": [0, 100, 200, 300, 400, 600, 800, 1200, 1800],
    "Jet3_eta": [-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5],
    "genBosonPt": [0, 100, 150, 200, 250, 300, 400, 600, 900, 1400],
}


def chain(path):
    out = ROOT.TChain("tEvent")
    out.Add(str(path))
    return out


def find_one(pattern):
    matches = sorted(glob.glob(pattern))
    if len(matches) != 1:
        raise RuntimeError(f"{pattern} matched {len(matches)} file(s): {matches[:4]}")
    return matches[0]


def has_branch(root_chain, branch):
    return bool(root_chain.GetListOfBranches().FindObject(branch))


def fold_flow(hist):
    nbins = hist.GetNbinsX()
    hist.SetBinContent(1, hist.GetBinContent(1) + hist.GetBinContent(0))
    hist.SetBinError(1, math.hypot(hist.GetBinError(1), hist.GetBinError(0)))
    hist.SetBinContent(nbins, hist.GetBinContent(nbins) + hist.GetBinContent(nbins + 1))
    hist.SetBinError(nbins, math.hypot(hist.GetBinError(nbins), hist.GetBinError(nbins + 1)))
    hist.SetBinContent(0, 0.0)
    hist.SetBinError(0, 0.0)
    hist.SetBinContent(nbins + 1, 0.0)
    hist.SetBinError(nbins + 1, 0.0)


def make_hist(root_chain, variable, edges, weight, name):
    hist = ROOT.TH1D(name, "", len(edges) - 1, array("d", [float(edge) for edge in edges]))
    hist.Sumw2()
    root_chain.Draw(f"{variable}>>{name}", weight, "goff")
    hist.SetDirectory(0)
    fold_flow(hist)
    return hist


def shape_score(target, proxy):
    abs_fracs = []
    signed_first = 0.0
    signed_last = 0.0
    for ibin in range(1, target.GetNbinsX() + 1):
        tval = target.GetBinContent(ibin)
        pval = proxy.GetBinContent(ibin)
        if tval <= 0:
            continue
        signed = (pval - tval) / tval
        if not abs_fracs:
            signed_first = signed
        signed_last = signed
        abs_fracs.append(abs(signed))
    return {
        "mean_abs_frac": sum(abs_fracs) / len(abs_fracs) if abs_fracs else 0.0,
        "max_abs_frac": max(abs_fracs) if abs_fracs else 0.0,
        "signed_first": signed_first,
        "signed_last": signed_last,
        "nbins_used": len(abs_fracs),
    }


def scaled_score(target, proxy):
    target_total = target.Integral(1, target.GetNbinsX())
    proxy_total = proxy.Integral(1, proxy.GetNbinsX())
    scale = target_total / proxy_total if proxy_total > 0 else 0.0
    proxy_scaled = proxy.Clone(f"{proxy.GetName()}_scaled")
    proxy_scaled.SetDirectory(0)
    proxy_scaled.Scale(scale)
    score = shape_score(target, proxy_scaled)
    score.update({
        "target_integral": target_total,
        "proxy_integral": proxy_total,
        "proxy_scale": scale,
    })
    return score


def sample_paths(skim_base, z_bin, dy_bin):
    medium = Path(skim_base) / "mediumchunks"
    z_pattern = str(medium / f"Zto2Nu-2Jets_Bin-2J-PTNuNu-{z_bin}*__sr0l.root")
    dy_pattern = str(medium / f"DYto2L-2Jets_Bin-2J-MLL-50-PTLL-{dy_bin}*__cr2l_mumu.root")
    return find_one(z_pattern), find_one(dy_pattern)


def main():
    parser = argparse.ArgumentParser(description="Diagnose Z(nunu) vs cleaned-DY closure by generator-pT bin.")
    parser.add_argument("--skimBase", default="skims")
    parser.add_argument("--lumiFb", type=float, default=122.2)
    parser.add_argument("--outPerBinCsv", default="scan_summaries/zll_closure_per_vpt_bin.csv")
    parser.add_argument("--outOracleCsv", default="scan_summaries/zll_closure_oracle_vpt_tf.csv")
    args = parser.parse_args()

    weight = f"w_lumi1pb*{args.lumiFb * 1000.0}"
    per_bin_rows = []
    cached = []

    for label, z_bin, dy_bin in DEFAULT_BINS:
        z_path, dy_path = sample_paths(args.skimBase, z_bin, dy_bin)
        z_chain = chain(z_path)
        dy_chain = chain(dy_path)
        norm_z = make_hist(z_chain, "hardMET_pt", VARIABLES["hardMET_pt"], weight, f"norm_z_{label}")
        norm_dy = make_hist(dy_chain, "hardMET_pt", VARIABLES["hardMET_pt"], weight, f"norm_dy_{label}")
        norm_score = scaled_score(norm_z, norm_dy)
        cached.append((label, z_chain, dy_chain, norm_score["proxy_scale"]))

        for variable, edges in VARIABLES.items():
            if not has_branch(z_chain, variable) or not has_branch(dy_chain, variable):
                continue
            target = make_hist(z_chain, variable, edges, weight, f"z_{label}_{variable}")
            proxy = make_hist(dy_chain, variable, edges, weight, f"dy_{label}_{variable}")
            row = {"bin": label, "variable": variable}
            row.update(scaled_score(target, proxy))
            row["target_entries"] = int(z_chain.GetEntries())
            row["proxy_entries"] = int(dy_chain.GetEntries())
            per_bin_rows.append(row)

    oracle_rows = []
    global_target = 0.0
    global_proxy = 0.0
    for label, z_chain, dy_chain, _scale in cached:
        target = make_hist(z_chain, "hardMET_pt", VARIABLES["hardMET_pt"], weight, f"global_norm_z_{label}")
        proxy = make_hist(dy_chain, "hardMET_pt", VARIABLES["hardMET_pt"], weight, f"global_norm_dy_{label}")
        global_target += target.Integral(1, target.GetNbinsX())
        global_proxy += proxy.Integral(1, proxy.GetNbinsX())
    global_scale = global_target / global_proxy if global_proxy > 0 else 0.0

    for variable, edges in VARIABLES.items():
        total_target = None
        total_global_proxy = None
        total_oracle_proxy = None
        for label, z_chain, dy_chain, oracle_scale in cached:
            if not has_branch(z_chain, variable) or not has_branch(dy_chain, variable):
                continue
            target = make_hist(z_chain, variable, edges, weight, f"oracle_z_{label}_{variable}")
            proxy = make_hist(dy_chain, variable, edges, weight, f"oracle_dy_{label}_{variable}")
            proxy_global = proxy.Clone(f"oracle_dy_global_{label}_{variable}")
            proxy_global.SetDirectory(0)
            proxy_global.Scale(global_scale)
            proxy_oracle = proxy.Clone(f"oracle_dy_vpt_{label}_{variable}")
            proxy_oracle.SetDirectory(0)
            proxy_oracle.Scale(oracle_scale)
            if total_target is None:
                total_target = target.Clone(f"oracle_total_z_{variable}")
                total_global_proxy = proxy_global.Clone(f"oracle_total_dy_global_{variable}")
                total_oracle_proxy = proxy_oracle.Clone(f"oracle_total_dy_vpt_{variable}")
                total_target.SetDirectory(0)
                total_global_proxy.SetDirectory(0)
                total_oracle_proxy.SetDirectory(0)
            else:
                total_target.Add(target)
                total_global_proxy.Add(proxy_global)
                total_oracle_proxy.Add(proxy_oracle)
        if total_target is None:
            continue
        global_score = shape_score(total_target, total_global_proxy)
        oracle_score = shape_score(total_target, total_oracle_proxy)
        oracle_rows.append({
            "variable": variable,
            "global_scale": global_scale,
            "global_mean_abs_frac": global_score["mean_abs_frac"],
            "global_max_abs_frac": global_score["max_abs_frac"],
            "oracle_vpt_mean_abs_frac": oracle_score["mean_abs_frac"],
            "oracle_vpt_max_abs_frac": oracle_score["max_abs_frac"],
            "oracle_vpt_signed_first": oracle_score["signed_first"],
            "oracle_vpt_signed_last": oracle_score["signed_last"],
        })

    for path, rows in [(args.outPerBinCsv, per_bin_rows), (args.outOracleCsv, oracle_rows)]:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"[DONE] wrote {path}")

    print("\n[PER-BIN hardMET/HT/genHT]")
    for row in per_bin_rows:
        if row["variable"] in ("hardMET_pt", "HT", "genHT"):
            print(
                f"{row['bin']:>8} {row['variable']:<10} scale={row['proxy_scale']:.4g} "
                f"mean={row['mean_abs_frac']:.4f} max={row['max_abs_frac']:.4f} "
                f"first={row['signed_first']:+.4f} last={row['signed_last']:+.4f}"
            )

    print("\n[GLOBAL VS VPT-ORACLE]")
    for row in oracle_rows:
        print(
            f"{row['variable']:<14} global_mean={row['global_mean_abs_frac']:.4f} "
            f"oracle_mean={row['oracle_vpt_mean_abs_frac']:.4f} "
            f"oracle_max={row['oracle_vpt_max_abs_frac']:.4f}"
        )


if __name__ == "__main__":
    main()

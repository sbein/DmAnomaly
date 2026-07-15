#!/usr/bin/env python3
import argparse
import glob
import json
import math
import shutil
import subprocess
import sys
from array import array
from pathlib import Path

import numpy as np
import uproot

from plot_zll_cutstage_vpt import (
    DEFAULT_BIN_LABELS,
    DEFAULT_YEAR,
    STAGES,
    discover_files,
    load_xsec_map,
    output_token,
    pretty_bin_label,
    primary_name,
    stage_output_name,
    xsec_pb_for,
)


KINEMATIC_STAGES = [
    "dyClean",
    "cleanedJetID",
    "preselection",
    "trigger",
    "leadJet100",
    "leadJet250",
]

VARIABLES = [
    {
        "name": "hardMET_pt",
        "title": "hard E_{T}^{miss} [GeV]",
        "edges": np.linspace(0.0, 1200.0, 31),
        "min": 0.0,
    },
    {
        "name": "HT",
        "title": "H_{T} [GeV]",
        "edges": np.linspace(0.0, 2000.0, 41),
        "min": 0.0,
    },
    {
        "name": "TradMET_pt",
        "title": "TradMET [GeV]",
        "edges": np.linspace(0.0, 1200.0, 31),
        "min": 0.0,
    },
    {
        "name": "nJetSelected",
        "title": "N_{jets}",
        "edges": np.arange(-0.5, 12.5 + 1.0, 1.0),
        "min": -0.5,
    },
    {
        "name": "Jet1_pt",
        "title": "leading jet p_{T} [GeV]",
        "edges": np.linspace(0.0, 1200.0, 31),
        "min": 0.0,
    },
    {
        "name": "MinDeltaPhiJetsHardMET",
        "title": "min #Delta#phi(j_{1-4}, hard E_{T}^{miss})",
        "edges": np.linspace(0.0, 3.2, 33),
        "min": 0.0,
    },
]


def stage_label_map():
    return {stage: label for stage, label in STAGES}


def output_subtitle(bin_labels):
    pretty = ", ".join(pretty_bin_label(label) for label in bin_labels)
    if len(bin_labels) == 1:
        return f"p_{{T}}^{{V}}: {pretty} GeV"
    return f"p_{{T}}^{{V}}: {pretty} GeV (#sigma)"


def parse_bin_labels(args):
    raw = args.binLabels or args.binLabel
    if not raw:
        return list(DEFAULT_BIN_LABELS)
    labels = [item.strip() for item in raw.split(",") if item.strip()]
    if not labels:
        raise RuntimeError("No valid pT bin labels were provided.")
    return labels


def fold_hist(values, weights, edges, xmin):
    if len(values) == 0:
        return np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    values = values[finite]
    weights = np.asarray(weights, dtype=float)[finite]
    if xmin is not None:
        keep = values >= float(xmin)
        values = values[keep]
        weights = weights[keep]
    if len(values) == 0:
        return np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    clipped = np.clip(values, edges[0] + 1e-6, edges[-1] - 1e-6)
    contents, _ = np.histogram(clipped, bins=edges, weights=weights)
    sumw2, _ = np.histogram(clipped, bins=edges, weights=weights * weights)
    return contents.astype(float), np.sqrt(sumw2.astype(float))


def raw_denominator(files):
    total = 0
    for path in files:
        with uproot.open(path) as root_file:
            if "tEvent" not in root_file:
                continue
            tree = root_file["tEvent"]
            needed = ["passStage_raw", "genBosonPt"]
            if any(name not in tree.keys() for name in needed):
                continue
            arrs = tree.arrays(needed, library="np")
            total += int(np.count_nonzero(arrs["passStage_raw"].astype(bool) & (arrs["genBosonPt"] > 0)))
    if total <= 0:
        raise RuntimeError("Raw diagnostic denominator is zero; cannot build xsec-stitched histogram.")
    return float(total)


def read_stage_variable_hist(files, stage, variable, event_weight):
    branch = f"passStage_{stage}"
    edges = variable["edges"]
    contents = np.zeros(len(edges) - 1, dtype=float)
    errors2 = np.zeros(len(edges) - 1, dtype=float)
    n_pass = 0
    n_files = 0
    failed = []
    for path in files:
        try:
            with uproot.open(path) as root_file:
                if "tEvent" not in root_file:
                    failed.append(path)
                    continue
                tree = root_file["tEvent"]
                needed = [variable["name"], branch, "genBosonPt"]
                missing = [name for name in needed if name not in tree.keys()]
                if missing:
                    failed.append(path)
                    continue
                arrs = tree.arrays(needed, library="np")
        except Exception:
            failed.append(path)
            continue
        keep = arrs[branch].astype(bool) & (arrs["genBosonPt"] > 0)
        values = arrs[variable["name"]][keep].astype(float)
        weights = np.ones(len(values), dtype=float) * float(event_weight)
        h, e = fold_hist(values, weights, edges, variable.get("min"))
        contents += h
        errors2 += e * e
        n_pass += int(np.count_nonzero(keep))
        n_files += 1
    return {
        "contents": contents,
        "errors": np.sqrt(errors2),
        "n_pass": n_pass,
        "n_files": n_files,
        "failed": failed,
    }


def empty_payload(edges):
    return {
        "contents": np.zeros(len(edges) - 1, dtype=float),
        "errors": np.zeros(len(edges) - 1, dtype=float),
        "n_pass": 0,
        "n_files": 0,
        "failed": [],
        "components": {},
    }


def add_payload(target, payload):
    target["contents"] += payload["contents"]
    target["errors"] = np.sqrt(target["errors"] ** 2 + payload["errors"] ** 2)
    target["n_pass"] += int(payload["n_pass"])
    target["n_files"] += int(payload["n_files"])
    target["failed"].extend(payload["failed"])


def read_stitched_variable_hist(skim_base, sample, bin_labels, stage, variable, year, xsec_map):
    combined = empty_payload(variable["edges"])
    for bin_label in bin_labels:
        files = discover_files(skim_base, bin_label, sample)
        if not files:
            raise RuntimeError(f"No diagnostic files found for sample={sample}, bin={bin_label}, skimBase={skim_base}")
        xsec = xsec_pb_for(sample, bin_label, year, xsec_map)
        denominator = raw_denominator(files)
        scale = xsec / denominator
        payload = read_stage_variable_hist(files, stage, variable, event_weight=scale)
        add_payload(combined, payload)
        combined["components"][bin_label] = {
            "primary": primary_name(sample, bin_label),
            "xsec_pb": xsec,
            "raw_denominator": denominator,
            "event_weight": scale,
            "n_pass": payload["n_pass"],
            "n_files": payload["n_files"],
            "weighted_integral": float(np.sum(payload["contents"])),
        }
    combined["weighted_integral"] = float(np.sum(combined["contents"]))
    return combined


def to_root_hist(ROOT, name, payload, edges):
    hist = ROOT.TH1D(name, "", len(edges) - 1, array("d", edges.tolist()))
    hist.Sumw2()
    hist.SetDirectory(0)
    for ibin, (content, error) in enumerate(zip(payload["contents"], payload["errors"]), start=1):
        hist.SetBinContent(ibin, float(content))
        hist.SetBinError(ibin, float(error))
    return hist


def normalize(hist):
    total = hist.Integral(1, hist.GetNbinsX())
    if total:
        hist.Scale(1.0 / total)
    return total


def ratio_hist(ROOT, num, den, name):
    out = num.Clone(name)
    out.Reset("ICESM")
    out.SetDirectory(0)
    for ibin in range(1, out.GetNbinsX() + 1):
        n = num.GetBinContent(ibin)
        d = den.GetBinContent(ibin)
        if d == 0:
            continue
        ratio = n / d
        rel2 = 0.0
        if n > 0:
            rel2 += (num.GetBinError(ibin) / n) ** 2
        if d > 0:
            rel2 += (den.GetBinError(ibin) / d) ** 2
        out.SetBinContent(ibin, ratio)
        out.SetBinError(ibin, ratio * math.sqrt(rel2) if rel2 else 0.0)
    return out


def draw_variable(ROOT, z_payload, dy_payload, stage, stage_label, variable, subtitle, out_dir):
    edges = variable["edges"]
    z = to_root_hist(ROOT, f"z_{stage}_{variable['name']}", z_payload, edges)
    dy = to_root_hist(ROOT, f"dy_{stage}_{variable['name']}", dy_payload, edges)
    z_total = normalize(z)
    dy_total = normalize(dy)

    z.SetLineColor(ROOT.kAzure + 2)
    z.SetMarkerColor(ROOT.kAzure + 2)
    z.SetMarkerStyle(20)
    z.SetMarkerSize(1.65)
    z.SetLineWidth(4)
    dy.SetLineColor(ROOT.kOrange + 7)
    dy.SetMarkerColor(ROOT.kOrange + 7)
    dy.SetMarkerStyle(25)
    dy.SetMarkerSize(1.65)
    dy.SetLineWidth(4)
    dy.SetLineStyle(2)

    canvas = ROOT.TCanvas(f"c_{stage}_{variable['name']}", "", 900, 900)
    top = ROOT.TPad(f"top_{stage}_{variable['name']}", "", 0.0, 0.32, 1.0, 1.0)
    bot = ROOT.TPad(f"bot_{stage}_{variable['name']}", "", 0.0, 0.00, 1.0, 0.32)
    top.SetMargin(0.17, 0.05, 0.03, 0.08)
    bot.SetMargin(0.17, 0.05, 0.40, 0.05)
    top.SetTicks(1, 1)
    bot.SetTicks(1, 1)
    top.Draw()
    bot.Draw()

    top.cd()
    ymax = max(z.GetMaximum(), dy.GetMaximum()) * 1.55
    z.SetMinimum(0.0)
    z.SetMaximum(ymax if ymax > 0 else 1.0)
    z.GetXaxis().SetLabelSize(0)
    z.GetYaxis().SetTitle("Unit-normalized MC")
    z.GetYaxis().SetTitleSize(0.070)
    z.GetYaxis().SetTitleOffset(1.12)
    z.GetYaxis().SetLabelSize(0.060)
    z.Draw("E1 X0")
    dy.Draw("E1 X0 SAME")

    legend = ROOT.TLegend(0.42, 0.66, 0.94, 0.86)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.047)
    legend.AddEntry(z, f"Z #rightarrow #nu#nu  N={z_payload['n_pass']}", "lep")
    legend.AddEntry(dy, f"DY #rightarrow #mu#mu proxy  N={dy_payload['n_pass']}", "lep")
    legend.Draw()

    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(62)
    latex.SetTextSize(0.070)
    latex.DrawLatex(0.16, 0.925, "CMS")
    latex.SetTextFont(52)
    latex.SetTextSize(0.058)
    latex.DrawLatex(0.30, 0.925, "Simulation")
    latex.SetTextFont(42)
    stage_text = f"{subtitle}; stage: {stage_label}"
    latex.SetTextSize(0.042 if len(stage_text) > 80 else 0.050)
    latex.DrawLatex(0.16, 0.872, stage_text)

    bot.cd()
    ratio = ratio_hist(ROOT, dy, z, f"ratio_{stage}_{variable['name']}")
    ratio.SetMarkerStyle(20)
    ratio.SetMarkerSize(1.45)
    ratio.SetLineColor(ROOT.kBlack)
    ratio.SetMarkerColor(ROOT.kBlack)
    ratio.SetMinimum(0.4)
    ratio.SetMaximum(1.6)
    ratio.GetYaxis().SetTitle("DY / Z#nu#nu")
    ratio.GetYaxis().SetTitleSize(0.088)
    ratio.GetYaxis().SetTitleOffset(0.68)
    ratio.GetYaxis().SetLabelSize(0.072)
    ratio.GetYaxis().SetNdivisions(505)
    ratio.GetXaxis().SetTitle(variable["title"])
    ratio.GetXaxis().SetTitleSize(0.098)
    ratio.GetXaxis().SetLabelSize(0.080)
    ratio.Draw("E1 X0")
    line = ROOT.TLine(ratio.GetXaxis().GetXmin(), 1.0, ratio.GetXaxis().GetXmax(), 1.0)
    line.SetLineStyle(2)
    line.Draw("SAME")

    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{variable['name']}.png"
    canvas.SaveAs(str(out_path))
    return out_path, {"z_integral": z_total, "dy_integral": dy_total}


def publish_tree(out_root, web_root, whiphtml):
    if web_root.exists():
        shutil.rmtree(web_root)
    web_root.mkdir(parents=True, exist_ok=True)
    for path in sorted(out_root.rglob("*")):
        rel = path.relative_to(out_root)
        dest = web_root / rel
        if path.is_dir():
            dest.mkdir(parents=True, exist_ok=True)
        else:
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, dest)
    if whiphtml:
        for stage_dir in sorted(web_root.iterdir()):
            if stage_dir.is_dir():
                subprocess.run([sys.executable, whiphtml, str(stage_dir / "*.png")], check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binLabel", default="")
    parser.add_argument("--binLabels", default="")
    parser.add_argument("--year", default=DEFAULT_YEAR)
    parser.add_argument("--skimBase", default="skims/cutstage_diag")
    parser.add_argument("--outDir", default="")
    parser.add_argument("--webDir", default="")
    parser.add_argument("--whiphtml", default="/data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py")
    parser.add_argument("--publish", action="store_true")
    args = parser.parse_args()

    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetErrorX(0)

    bin_labels = parse_bin_labels(args)
    out_label = output_token(bin_labels)
    subtitle = output_subtitle(bin_labels)
    xsec_map = load_xsec_map()
    labels = stage_label_map()
    out_root = Path(args.outDir or f"plots/ZllCutStageKinematics_2024/{out_label}")
    web_root = Path(args.webDir or f"/afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCutStageKinematics_2024_{out_label}")
    if out_root.exists():
        shutil.rmtree(out_root)
    out_root.mkdir(parents=True, exist_ok=True)

    summary = {
        "bin_labels": bin_labels,
        "output_label": out_label,
        "skim_base": args.skimBase,
        "stages": {},
        "variables": [item["name"] for item in VARIABLES],
        "note": "Kinematic variables are plotted from the cleaned diagnostic branches; pages start at dyClean because earlier stages do not yet define the cleaned DY proxy kinematics.",
    }
    output_pngs = []
    for stage in KINEMATIC_STAGES:
        stage_dir = out_root / stage_output_name(stage)
        summary["stages"][stage] = {"label": labels.get(stage, stage), "variables": {}}
        for variable in VARIABLES:
            z_payload = read_stitched_variable_hist(args.skimBase, "z", bin_labels, stage, variable, args.year, xsec_map)
            dy_payload = read_stitched_variable_hist(args.skimBase, "dy", bin_labels, stage, variable, args.year, xsec_map)
            png, info = draw_variable(ROOT, z_payload, dy_payload, stage, labels.get(stage, stage), variable, subtitle, stage_dir)
            output_pngs.append(str(png))
            summary["stages"][stage]["variables"][variable["name"]] = {
                "z_n_pass": z_payload["n_pass"],
                "dy_n_pass": dy_payload["n_pass"],
                **info,
                "failed_z_files": sorted(set(z_payload["failed"])),
                "failed_dy_files": sorted(set(dy_payload["failed"])),
            }

    with open(out_root / "summary.json", "w") as fp:
        json.dump(summary, fp, indent=2, sort_keys=True)
        fp.write("\n")
    if args.publish:
        publish_tree(out_root, web_root, args.whiphtml)
        print(f"[DONE] Published {len(output_pngs)} png(s) to {web_root}")
    print(f"[DONE] Wrote {len(output_pngs)} png(s) to {out_root}")


if __name__ == "__main__":
    main()

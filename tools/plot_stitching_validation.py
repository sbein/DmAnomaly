#!/usr/bin/env python3
"""
MC stitching validation plots from mediumchunk skims.

Each plot overlays the individual generator-bin samples within one process
family. This is intentionally separate from the stacked data/MC plotter: the
goal here is to see whether neighboring generator bins join smoothly after the
normal luminosity weights have been applied.
"""

import argparse
import json
import os
import re
from pathlib import Path

import ROOT

from plot_control_regions import (
    clean_plot_output_dir,
    fold_flow_bins,
    has_branch,
    load_config,
    make_chain,
    plot_style,
    required_branches_for_expr,
)


ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetErrorX(0)

COLOR_SEQUENCE = [
    ROOT.TColor.GetColor("#5790FC"),
    ROOT.TColor.GetColor("#F89C20"),
    ROOT.TColor.GetColor("#964A8B"),
    ROOT.TColor.GetColor("#9C9CA1"),
    ROOT.TColor.GetColor("#E42536"),
    ROOT.TColor.GetColor("#A2AD00"),
    ROOT.TColor.GetColor("#7A21DD"),
    ROOT.TColor.GetColor("#3F90DA"),
    ROOT.TColor.GetColor("#FFA90E"),
    ROOT.TColor.GetColor("#832DB6"),
]


def sanitize_name(text):
    return re.sub(r"[^A-Za-z0-9_]+", "_", str(text)).strip("_")


def sample_bin_low(path):
    name = Path(path).name
    match = re.search(r"(?:HT|PTNuNu|PTLNu|PTLL)-(\d+)(?:to(\d+))?", name)
    if not match:
        return 10**9
    return int(match.group(1))


def sample_label(path):
    name = Path(path).name
    match = re.search(r"(HT|PTNuNu|PTLNu|PTLL)-(\d+(?:to\d+)?|\d+)", name)
    if match:
        label = match.group(0)
        return (
            label.replace("PTNuNu", "pTnunu")
            .replace("PTLNu", "pTlnu")
            .replace("PTLL", "pTll")
        )
    return Path(path).stem.split("__", 1)[0].split("_RunIII", 1)[0]


def expanded_group_paths(config, group, region):
    medium_dir = Path(config.get("mediumchunks_dir", "skims/mediumchunks"))
    paths = []
    for pattern in group.get("patterns", []):
        full_pattern = medium_dir / pattern.format(region=region)
        paths.extend(Path(p) for p in sorted(full_pattern.parent.glob(full_pattern.name)))
    return sorted(set(paths), key=lambda path: (sample_bin_low(path), path.name))


def choose_expr(chain, variable):
    candidates = [variable["name"]] + list(variable.get("fallbacks", []))
    for expr in candidates:
        branches = required_branches_for_expr(expr)
        if all(has_branch(chain, branch) for branch in branches):
            return expr
    return None


def weight_expr(config, chain):
    if has_branch(chain, "w_lumi1pb"):
        lumi_pb = float(config.get("lumi_fb", 1.0)) * 1000.0
        return f"w_lumi1pb*{lumi_pb}"
    return "1"


def make_hist(config, group, region, variable, path, idx):
    _, chain = make_chain([path], preferred_tree=config.get("tree_name", "tEvent"))
    expr = choose_expr(chain, variable)
    if expr is None:
        print(f"[WARN] {path.name}: none of { [variable['name']] + variable.get('fallbacks', []) } exists; skipping")
        return None

    hist = ROOT.TH1D(
        f"h_{sanitize_name(group['name'])}_{sanitize_name(region)}_{idx}",
        "",
        int(variable["nbins"]),
        float(variable["xmin"]),
        float(variable["xmax"]),
    )
    hist.Sumw2()
    cut = f"({config.get('selection', '1')})*({weight_expr(config, chain)})"
    chain.Draw(f"{expr}>>{hist.GetName()}", cut, "goff")
    hist.SetDirectory(0)
    hist.SetTitle("")
    fold_flow_bins(hist)
    color = COLOR_SEQUENCE[idx % len(COLOR_SEQUENCE)]
    hist.SetLineColor(color)
    hist.SetMarkerColor(color)
    hist.SetFillStyle(0)
    hist.SetLineWidth(4)
    return {
        "hist": hist,
        "path": path,
        "expr": expr,
        "label": sample_label(path),
    }


def draw_boundaries(boundaries, ymin, ymax, xmin, xmax):
    keep = []
    for boundary in boundaries:
        x = float(boundary)
        if x <= xmin or x >= xmax:
            continue
        line = ROOT.TLine(x, ymin, x, ymax)
        line.SetLineStyle(2)
        line.SetLineWidth(2)
        line.SetLineColor(ROOT.kGray + 1)
        line.Draw("SAME")
        keep.append(line)
    return keep


def add_one_panel_labels(config, group, region):
    keep = []
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(42)
    latex.SetTextSize(0.052)
    cms_text = "#bf{CMS}"
    cms_label = config.get("cms_label", "Simulation")
    if cms_label:
        cms_text += f" #it{{{cms_label}}}"
    latex.DrawLatex(0.18, 0.84, cms_text)

    detail = ROOT.TLatex()
    detail.SetNDC(True)
    detail.SetTextFont(42)
    detail.SetTextSize(0.041)
    detail.DrawLatex(0.18, 0.775, f"{group.get('label', group['name'])}, {region}")

    lumi = ROOT.TLatex()
    lumi.SetNDC(True)
    lumi.SetTextFont(42)
    lumi.SetTextAlign(31)
    lumi.SetTextSize(0.044)
    lumi.DrawLatex(
        0.955,
        0.925,
        f"{float(config.get('lumi_fb', 0.0)):.1f} fb^{{-1}} (13.6 TeV), {config.get('era', '')}",
    )
    keep.extend([latex, detail, lumi])
    return keep


def draw_group_region(config, group, region, paths, output_dir):
    variable = group["variable"]
    records = []
    for idx, path in enumerate(paths):
        record = make_hist(config, group, region, variable, path, idx)
        if record and record["hist"].Integral(0, record["hist"].GetNbinsX() + 1) > 0:
            records.append(record)

    if not records:
        print(f"[SKIP] {group['name']} {region}: no positive-yield mediumchunk histograms")
        return None

    style = plot_style(config)
    canvas = ROOT.TCanvas(
        f"c_stitch_{sanitize_name(group['name'])}_{sanitize_name(region)}",
        "",
        int(config.get("canvas_width", 900)),
        int(config.get("canvas_height", 780)),
    )
    canvas.SetLeftMargin(0.16)
    canvas.SetRightMargin(0.045)
    canvas.SetTopMargin(0.11)
    canvas.SetBottomMargin(0.145)
    logy = bool(variable.get("logy", config.get("default_logy", True)))
    if logy:
        canvas.SetLogy()

    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])
    frame = ROOT.TH1D(
        f"h_frame_{sanitize_name(group['name'])}_{sanitize_name(region)}",
        "",
        int(variable["nbins"]),
        xmin,
        xmax,
    )
    frame.SetDirectory(0)
    ymax = max(record["hist"].GetMaximum() for record in records)
    ymin = float(variable.get("ymin", 0.05 if logy else 0.0))
    frame.SetMinimum(ymin)
    frame.SetMaximum(float(variable.get("ymax", ymax * (80.0 if logy else 1.45))))
    frame.GetXaxis().SetTitle(variable.get("title", variable["name"]))
    frame.GetYaxis().SetTitle("Events")
    frame.GetXaxis().SetTitleSize(style["top_y_title_size"] * 0.82)
    frame.GetYaxis().SetTitleSize(style["top_y_title_size"])
    frame.GetXaxis().SetLabelSize(style["top_y_label_size"])
    frame.GetYaxis().SetLabelSize(style["top_y_label_size"])
    frame.GetXaxis().SetTitleOffset(0.90)
    frame.GetYaxis().SetTitleOffset(0.82)
    frame.SetTitle("")
    frame.Draw("AXIS")

    keep = [canvas, frame]
    keep.extend(draw_boundaries(group.get("boundaries", []), ymin, frame.GetMaximum(), xmin, xmax))
    for record in records:
        record["hist"].Draw("HIST SAME")
        keep.append(record["hist"])

    legend = ROOT.TLegend(0.58, 0.50, 0.965, 0.82)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.045 if len(records) <= 6 else 0.038)
    for record in records:
        legend.AddEntry(record["hist"], record["label"], "l")
    legend.Draw()
    keep.append(legend)

    keep.extend(add_one_panel_labels(config, group, region))

    canvas.RedrawAxis()
    output_dir.mkdir(parents=True, exist_ok=True)
    out = output_dir / f"{group['name']}__{region}__{variable['name']}.png"
    canvas.SaveAs(str(out))
    print(f"[OK] {out} ({len(records)} component histograms)")
    return out, keep


def main():
    ap = argparse.ArgumentParser(description="Overlay mediumchunk MC bin samples for stitching validation.")
    ap.add_argument("--config", default="configs/stitching_validation_2024.json")
    ap.add_argument("--onlyGroup", action="append", default=[])
    ap.add_argument("--onlyRegion", action="append", default=[])
    args = ap.parse_args()

    config = load_config(args.config)
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    if not args.onlyGroup and not args.onlyRegion and config.get("clean_output_dir", True):
        clean_plot_output_dir(output_dir, patterns=("*.png",))

    wanted_groups = set(args.onlyGroup)
    wanted_regions = set(args.onlyRegion)
    produced = []
    keep_all = []
    for group in config.get("groups", []):
        if wanted_groups and group["name"] not in wanted_groups:
            continue
        regions = group.get("regions", config.get("regions", []))
        for region in regions:
            if wanted_regions and region not in wanted_regions:
                continue
            paths = expanded_group_paths(config, group, region)
            if not paths:
                print(f"[SKIP] {group['name']} {region}: no mediumchunk files matched")
                continue
            result = draw_group_region(config, group, region, paths, output_dir)
            if result:
                out, keep = result
                produced.append(out)
                keep_all.extend(keep)

    manifest = {
        "config": args.config,
        "outputs": [str(path) for path in produced],
    }
    with open(output_dir / "stitching_manifest.json", "w") as fp:
        json.dump(manifest, fp, indent=2, sort_keys=True)
        fp.write("\n")
    print(f"[DONE] Wrote {len(produced)} stitching validation plot(s) to {output_dir}")


if __name__ == "__main__":
    main()

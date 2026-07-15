#!/usr/bin/env python3
"""
Config-driven CMS-style control-region plotting for flat Run-3 ntuples.
"""

import argparse
import glob
import json
import os
import shutil
from pathlib import Path

import ROOT
import uproot

from utils import get_flat_tree


ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetErrorX(0)

STYLE_PROFILES = {
    "standard": {
        "cms_text_size": 0.045,
        "data_marker_size": 1.0,
        "ratio_marker_size": 0.9,
        "legend_text_size": 0.043,
        "legend_box": (0.66, 0.61, 0.945, 0.89),
        "data_legend_box": (0.18, 0.675, 0.48, 0.765),
        "mc_legend_box": (0.68, 0.56, 0.975, 0.86),
        "top_y_title_size": 0.055,
        "top_y_label_size": 0.045,
        "top_y_title_offset": 1.15,
        "lumi_text_size": 0.05,
        "cms_label_y": 0.80,
        "lumi_label_y": 0.925,
        "ratio_x_title_size": 0.13,
        "ratio_y_title_size": 0.12,
        "ratio_x_label_size": 0.11,
        "ratio_y_label_size": 0.10,
        "ratio_y_title_offset": 0.52,
        "ratio_x_ndivisions": 505,
    },
    "slide": {
        "cms_text_size": 0.070,
        "data_marker_size": 2.10,
        "ratio_marker_size": 1.75,
        "legend_text_size": 0.064,
        "legend_box": (0.54, 0.54, 0.965, 0.89),
        "data_legend_box": (0.18, 0.675, 0.52, 0.765),
        "mc_legend_box": (0.72, 0.54, 0.985, 0.855),
        "top_y_title_size": 0.096,
        "top_y_label_size": 0.084,
        "top_y_title_offset": 0.74,
        "lumi_text_size": 0.07,
        "cms_label_y": 0.795,
        "lumi_label_y": 0.9,
        "ratio_x_title_size": 0.18,
        "ratio_y_title_size": 0.18,
        "ratio_x_label_size": 0.135,
        "ratio_y_label_size": 0.14,
        "ratio_y_title_offset": 0.32,
        "ratio_x_ndivisions": 505,
    },
}


def load_config(path):
    with open(path) as fp:
        return expand_env(json.load(fp))


def expand_env(obj):
    if isinstance(obj, dict):
        return {key: expand_env(value) for key, value in obj.items()}
    if isinstance(obj, list):
        return [expand_env(value) for value in obj]
    if isinstance(obj, str):
        return os.path.expandvars(obj)
    return obj


def expand_paths(items):
    out = []
    for item in items:
        matches = sorted(glob.glob(str(item)))
        if matches:
            out.extend(Path(path) for path in matches)
        else:
            out.append(Path(item))
    return out


def existing_input_paths(items, label, skip_missing=True):
    paths = expand_paths(items)
    existing = [path for path in paths if Path(path).exists()]
    missing = [path for path in paths if not Path(path).exists()]
    if missing:
        message = f"{label}: missing input file(s): {[str(path) for path in missing]}"
        if not existing and not skip_missing:
            raise FileNotFoundError(message)
        print(f"[WARN] {message}")
    if not existing and skip_missing:
        print(f"[SKIP] {label}: no existing input files")
    return existing


def resolve_tree_name(paths, preferred=None):
    names = set()
    for path in paths:
        with uproot.open(path) as root_file:
            name, _ = get_flat_tree(root_file, preferred=preferred)
            names.add(name)
    if len(names) != 1:
        raise RuntimeError(f"Input files do not share one flat-tree name: {sorted(names)}")
    return names.pop()


def make_chain(paths, preferred_tree=None):
    tree_name = resolve_tree_name(paths, preferred=preferred_tree)
    chain = ROOT.TChain(tree_name)
    for path in paths:
        if chain.Add(str(path)) == 0:
            raise RuntimeError(f"Could not add {path} to {tree_name} chain")
    return tree_name, chain


def has_branch(chain, branch):
    return bool(chain.GetBranch(branch))


def ensure_branches(chain, branches, label):
    missing = sorted([b for b in branches if b and not has_branch(chain, b)])
    if missing:
        raise RuntimeError(f"{label} is missing required branches: {missing}")


def draw_hist(chain, name, expr, cut, nbins, xmin, xmax):
    chain.Draw(f"{expr}>>{name}({nbins},{xmin},{xmax})", cut, "goff")
    hist = ROOT.gDirectory.Get(name)
    if not hist:
        raise RuntimeError(f"Could not retrieve histogram {name}")
    if hist.GetSumw2N() == 0:
        hist.Sumw2()
    hist.SetDirectory(0)
    hist.SetTitle("")
    return hist


def fold_flow_bins(hist):
    """Fold underflow and overflow into the first and last visible bins."""
    nbins = hist.GetNbinsX()
    for flow_bin, visible_bin in ((0, 1), (nbins + 1, nbins)):
        visible = hist.GetBinContent(visible_bin)
        flow = hist.GetBinContent(flow_bin)
        visible_err = hist.GetBinError(visible_bin)
        flow_err = hist.GetBinError(flow_bin)
        hist.SetBinContent(visible_bin, visible + flow)
        hist.SetBinError(visible_bin, (visible_err**2 + flow_err**2) ** 0.5)
        hist.SetBinContent(flow_bin, 0.0)
        hist.SetBinError(flow_bin, 0.0)


def plot_style(config):
    profile = config.get("style_profile", "standard")
    if profile not in STYLE_PROFILES:
        raise RuntimeError(f"Unknown style_profile '{profile}'")
    return STYLE_PROFILES[profile]


def variable_logy(config, variable):
    return bool(variable.get("logy", config.get("default_logy", False)))


def add_cms_labels(pad, cms_label, era, lumi_fb, style):
    pad.cd()
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(42)
    latex.SetTextSize(style["cms_text_size"])
    cms_text = "#bf{CMS}"
    if cms_label:
        cms_text += f" #it{{{cms_label}}}"
    latex.DrawLatex(0.18, style.get("cms_label_y", 0.80), cms_text)
    latex.SetTextAlign(31)
    latex.SetTextSize(style.get("lumi_text_size", style["cms_text_size"] * 0.90))
    latex.DrawLatex(0.95, style.get("lumi_label_y", 0.925), f"{lumi_fb:.1f} fb^{{-1}} (13.6 TeV), {era}")
    return latex


def make_ratio_hist(data_hist, mc_hist, name):
    ratio = data_hist.Clone(name)
    ratio.Reset("ICESM")
    ratio.SetDirectory(0)
    ratio.SetTitle("")
    for ibin in range(1, ratio.GetNbinsX() + 1):
        data = data_hist.GetBinContent(ibin)
        mc = mc_hist.GetBinContent(ibin)
        if mc <= 0:
            ratio.SetBinContent(ibin, 0.0)
            ratio.SetBinError(ibin, 0.0)
            continue
        ratio.SetBinContent(ibin, data / mc)
        ratio.SetBinError(ibin, data_hist.GetBinError(ibin) / mc)
    return ratio


def make_mc_uncertainty_band(total_mc, name):
    nbins = total_mc.GetNbinsX()
    band = ROOT.TGraphAsymmErrors(nbins)
    band.SetName(name)
    band.SetTitle("")
    band.SetMarkerSize(0)
    band.SetLineColor(ROOT.kGray + 2)
    band.SetLineWidth(0)
    try:
        band.SetFillColorAlpha(ROOT.kGray + 1, 0.90)
    except AttributeError:
        band.SetFillColor(ROOT.kGray + 1)
    band.SetFillStyle(3345)
    xaxis = total_mc.GetXaxis()
    for ibin in range(1, nbins + 1):
        xlow = xaxis.GetBinLowEdge(ibin)
        xhigh = xaxis.GetBinUpEdge(ibin)
        idx = ibin - 1
        xerr = 0.5 * (xhigh - xlow)
        yerr = total_mc.GetBinError(ibin)
        band.SetPoint(idx, 0.5 * (xlow + xhigh), total_mc.GetBinContent(ibin))
        band.SetPointError(idx, xerr, xerr, yerr, yerr)
    return band


def make_ratio_uncertainty_band(total_mc, name):
    nbins = total_mc.GetNbinsX()
    band = ROOT.TGraphAsymmErrors(nbins)
    band.SetName(name)
    band.SetTitle("")
    band.SetMarkerSize(0)
    band.SetLineColor(ROOT.kGray + 2)
    band.SetLineWidth(0)
    try:
        band.SetFillColorAlpha(ROOT.kGray + 1, 0.90)
    except AttributeError:
        band.SetFillColor(ROOT.kGray + 1)
    band.SetFillStyle(3354)
    for ibin in range(1, nbins + 1):
        mc = total_mc.GetBinContent(ibin)
        err = total_mc.GetBinError(ibin)
        xaxis = total_mc.GetXaxis()
        xlow = xaxis.GetBinLowEdge(ibin)
        xhigh = xaxis.GetBinUpEdge(ibin)
        xcenter = 0.5 * (xlow + xhigh)
        xerr = 0.5 * (xhigh - xlow)
        yerr = err / mc if mc > 0 else 0.0
        idx = ibin - 1
        band.SetPoint(idx, xcenter, 1.0)
        band.SetPointError(idx, xerr, xerr, yerr, yerr)
    return band


def style_data(hist, style):
    hist.SetMarkerStyle(20)
    hist.SetMarkerSize(style["data_marker_size"])
    hist.SetLineColor(ROOT.kBlack)
    hist.SetMarkerColor(ROOT.kBlack)
    hist.SetLineWidth(2)


def style_mc(hist, color):
    hist.SetFillColor(color)
    hist.SetLineColor(ROOT.kBlack)
    hist.SetLineWidth(1)


def format_event_count(value):
    n = int(round(value))
    return str(n)


def resolve_color(color):
    if isinstance(color, str):
        return ROOT.TColor.GetColor(color)
    return int(color)


def required_branches_for_expr(expr):
    # Configs should use simple branch expressions for now.
    return [expr] if expr.replace("_", "").isalnum() else []


def ordered_mc_processes(config, ordering_variable):
    processes = list(config["mc_processes"])
    skip_missing = bool(config.get("skip_missing_mc", True))
    min_yield = float(config.get("min_mc_yield", 0.0))
    override = config.get("stack_order", [])
    if override:
        by_name = {proc["name"]: proc for proc in processes}
        missing = [name for name in override if name not in by_name]
        if missing:
            raise RuntimeError(f"stack_order names are not in mc_processes: {missing}")
        remainder = [proc for proc in processes if proc["name"] not in override]
        ordered = [by_name[name] for name in override] + remainder
        print(f"[INFO] Using manual stack order: {[proc['name'] for proc in ordered]}")
        return ordered

    lumi_pb = float(config["lumi_fb"]) * 1000.0
    expr = ordering_variable.get("expr", ordering_variable["name"])
    required = required_branches_for_expr(expr)
    nbins = int(ordering_variable["nbins"])
    xmin = float(ordering_variable["xmin"])
    xmax = float(ordering_variable["xmax"])
    central_bin = max(1, (nbins + 1) // 2)
    scored = []
    for proc in processes:
        paths = existing_input_paths(proc["files"], proc["label"], skip_missing=skip_missing)
        if not paths:
            continue
        _, chain = make_chain(paths, preferred_tree=config.get("tree_name"))
        ensure_branches(chain, required, proc["label"])
        weight = proc.get("weight", f"w_lumi1pb*{lumi_pb}")
        hist = draw_hist(
            chain,
            f"h_stack_order_{proc['name']}",
            expr,
            f"({config.get('selection', '1')})*({weight})",
            nbins,
            xmin,
            xmax,
        )
        fold_flow_bins(hist)
        total_yield = hist.Integral(1, hist.GetNbinsX())
        if total_yield < min_yield:
            print(f"[SKIP] {proc['label']}: weighted yield {total_yield:.6g} < min_mc_yield={min_yield:.6g}")
            continue
        proc = dict(proc)
        proc["_expanded_files"] = [str(path) for path in paths]
        scored.append((hist.GetBinContent(central_bin), proc))

    if not scored:
        raise RuntimeError("No MC processes survived missing-file/yield filtering.")

    # THStack draws later additions on top, so smaller contributions go in first.
    scored.sort(key=lambda item: (item[0], item[1]["name"]))
    ordered = [proc for _, proc in scored]
    print(
        f"[INFO] Dynamic stack order from {ordering_variable['name']} central bin "
        f"{central_bin}: {[(proc['name'], score) for score, proc in scored]}"
    )
    return ordered


def build_plot_payload(config, variable, mc_processes):
    data_files = expand_paths(config["data_files"])
    selection = config.get("selection", "1")
    lumi_fb = float(config["lumi_fb"])
    lumi_pb = lumi_fb * 1000.0

    _, data_chain = make_chain(data_files, preferred_tree=config.get("tree_name"))
    expr = variable.get("expr", variable["name"])
    required = required_branches_for_expr(expr)
    ensure_branches(data_chain, required, "data")

    nbins = int(variable["nbins"])
    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])

    data_hist = draw_hist(
        data_chain,
        f"h_data_{variable['name']}",
        expr,
        selection,
        nbins,
        xmin,
        xmax,
    )
    fold_flow_bins(data_hist)
    style_data(data_hist, plot_style(config))

    stack = ROOT.THStack(f"stack_{variable['name']}", "")
    stack.SetTitle("")
    total_mc = ROOT.TH1F(f"h_totalmc_{variable['name']}", "", nbins, xmin, xmax)
    total_mc.Sumw2()
    total_mc.SetDirectory(0)
    total_mc.SetTitle("")
    keep = [data_hist, stack, total_mc]
    legend_entries = []

    for proc in mc_processes:
        paths = proc.get("_expanded_files") or expand_paths(proc["files"])
        _, chain = make_chain(paths, preferred_tree=config.get("tree_name"))
        ensure_branches(chain, required, proc["label"])
        weight = proc.get("weight", f"w_lumi1pb*{lumi_pb}")
        hist = draw_hist(
            chain,
            f"h_{proc['name']}_{variable['name']}",
            expr,
            f"({selection})*({weight})",
            nbins,
            xmin,
            xmax,
        )
        fold_flow_bins(hist)
        style_mc(hist, resolve_color(proc.get("color", ROOT.kGray + 1)))
        stack.Add(hist)
        total_mc.Add(hist)
        keep.append(hist)
        legend_entries.append((hist, proc["label"]))

    mc_uncertainty = make_mc_uncertainty_band(total_mc, f"h_mcunc_{variable['name']}")
    ratio_uncertainty = make_ratio_uncertainty_band(total_mc, f"h_ratio_mcunc_{variable['name']}")
    keep.extend([mc_uncertainty, ratio_uncertainty])

    return {
        "variable": variable,
        "data_hist": data_hist,
        "stack": stack,
        "total_mc": total_mc,
        "legend_entries": legend_entries,
        "mc_uncertainty": mc_uncertainty,
        "ratio_uncertainty": ratio_uncertainty,
        "keep": keep,
    }


def common_y_ranges(config, payloads):
    ranges = {}
    for payload in payloads:
        variable = payload["variable"]
        logy = variable_logy(config, variable)
        key = "log" if logy else "linear"
        ymax = max(payload["data_hist"].GetMaximum(), payload["total_mc"].GetMaximum())
        if logy:
            ymin = max(0.1, float(variable.get("ymin", 0.1)))
            candidate = max(10.0, ymax * float(variable.get("ymax_scale", 30.0)))
        else:
            ymin = 0.0
            candidate = max(1.0, ymax * float(variable.get("ymax_scale", 1.45)))
        previous = ranges.get(key)
        if previous is None:
            ranges[key] = {"ymin": ymin, "ymax": candidate}
        else:
            previous["ymin"] = min(previous["ymin"], ymin)
            previous["ymax"] = max(previous["ymax"], candidate)
    return ranges


def make_plot(config, payload, output_dir, shared_ranges=None, root_out=None):
    variable = payload["variable"]
    data_hist = payload["data_hist"]
    stack = payload["stack"]
    total_mc = payload["total_mc"]
    legend_entries = payload["legend_entries"]
    mc_uncertainty = payload["mc_uncertainty"]
    ratio_uncertainty = payload["ratio_uncertainty"]
    keep = list(payload["keep"])

    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])
    xtitle = variable.get("title", variable.get("expr", variable["name"]))
    style = plot_style(config)
    logy = variable_logy(config, variable)

    canvas = ROOT.TCanvas(f"c_{variable['name']}", "", 900, 900)
    canvas.SetTitle("")
    pad_top = ROOT.TPad(f"pad_top_{variable['name']}", "", 0.0, 0.34, 1.0, 1.0)
    pad_bot = ROOT.TPad(f"pad_bot_{variable['name']}", "", 0.0, 0.00, 1.0, 0.34)
    pad_top.SetMargin(0.15, 0.05, 0.03, 0.12)
    pad_bot.SetMargin(0.15, 0.05, 0.40, 0.04)
    pad_top.SetTicks(1, 1)
    pad_bot.SetTicks(1, 1)
    if logy:
        pad_top.SetLogy(True)
    pad_top.Draw()
    pad_bot.Draw()
    keep.extend([canvas, pad_top, pad_bot])

    pad_top.cd()
    if shared_ranges and config.get("common_y_range", False):
        key = "log" if logy else "linear"
        yrange = shared_ranges[key]
        stack.SetMinimum(yrange["ymin"] * 10.0 if logy else yrange["ymin"])
        stack.SetMaximum(yrange["ymax"])
    else:
        ymax = max(data_hist.GetMaximum(), total_mc.GetMaximum())
        if logy:
            stack.SetMinimum(max(1.0, variable.get("ymin", 0.1) * 10.0))
            stack.SetMaximum(max(10.0, ymax * float(variable.get("ymax_scale", 30.0))))
        else:
            stack.SetMinimum(0.0)
            stack.SetMaximum(max(1.0, ymax * float(variable.get("ymax_scale", 1.45))))
    stack.Draw("HIST")
    stack.GetXaxis().SetLabelSize(0)
    stack.GetYaxis().SetTitle("Events")
    stack.GetYaxis().SetTitleSize(style["top_y_title_size"])
    stack.GetYaxis().SetLabelSize(style["top_y_label_size"])
    stack.GetYaxis().SetTitleOffset(style["top_y_title_offset"])
    mc_uncertainty.Draw("E2 SAME")
    data_hist.Draw("E1 X0 SAME")

    data_legend = ROOT.TLegend(*style["data_legend_box"])
    data_legend.SetBorderSize(0)
    data_legend.SetFillStyle(0)
    data_legend.SetTextSize(style["legend_text_size"])
    data_legend.AddEntry(
        data_hist,
        f"{config.get('data_label', 'Data')} ({format_event_count(data_hist.GetEntries())})",
        "lep",
    )
    data_legend.Draw()

    mc_legend = ROOT.TLegend(*style["mc_legend_box"])
    mc_legend.SetBorderSize(0)
    mc_legend.SetFillStyle(0)
    mc_legend.SetTextSize(style["legend_text_size"])
    for hist, label in reversed(legend_entries):
        mc_legend.AddEntry(hist, label, "f")
    mc_legend.Draw()
    keep.extend([data_legend, mc_legend])
    keep.append(add_cms_labels(pad_top, config.get("cms_label", "Preliminary"), config["era"], float(config["lumi_fb"]), style))

    pad_bot.cd()
    ratio = make_ratio_hist(data_hist, total_mc, f"h_ratio_{variable['name']}")
    ratio.SetMarkerStyle(20)
    ratio.SetMarkerSize(style["ratio_marker_size"])
    ratio.SetLineColor(ROOT.kBlack)
    ratio.GetXaxis().SetTitle(xtitle)
    ratio.GetYaxis().SetTitle("Data / MC")
    ratio.GetXaxis().SetTitleSize(style["ratio_x_title_size"])
    ratio.GetYaxis().SetTitleSize(style["ratio_y_title_size"])
    ratio.GetXaxis().SetLabelSize(style["ratio_x_label_size"])
    ratio.GetYaxis().SetLabelSize(style["ratio_y_label_size"])
    ratio.GetYaxis().SetTitleOffset(style["ratio_y_title_offset"])
    ratio.GetYaxis().SetNdivisions(505)
    ratio.GetXaxis().SetNdivisions(int(style.get("ratio_x_ndivisions", 505)))
    ratio.SetMinimum(float(variable.get("ratio_min", 0.0)))
    ratio.SetMaximum(float(variable.get("ratio_max", 2.0)))
    ratio.Draw("AXIS")
    ratio_uncertainty.Draw("2 SAME")
    line = ROOT.TLine(xmin, 1.0, xmax, 1.0)
    line.SetLineStyle(2)
    line.SetLineColor(ROOT.kGray + 2)
    line.Draw()
    ratio.Draw("E1 X0 SAME")
    keep.extend([ratio, line])

    output_dir.mkdir(parents=True, exist_ok=True)
    png_path = output_dir / f"{variable['name']}.png"
    canvas.SaveAs(str(png_path))

    if root_out is not None:
        root_out.cd()
        canvas.Write()
        data_hist.Write()
        total_mc.Write()
        mc_uncertainty.Write()
        ratio.Write()
        ratio_uncertainty.Write()

    return png_path, keep


def copy_outputs(paths, web_dir, clean=False):
    if not web_dir or "$" in web_dir:
        return
    web_path = Path(web_dir)
    web_path.mkdir(parents=True, exist_ok=True)
    if clean:
        clean_plot_output_dir(web_path, patterns=("*.png",))
    for path in paths:
        shutil.copy2(path, web_path / path.name)


def clean_plot_output_dir(output_dir, patterns=("*.png",)):
    removed = []
    for pattern in patterns:
        for path in sorted(output_dir.glob(pattern)):
            if path.is_file():
                path.unlink()
                removed.append(path)
    if removed:
        print(f"[INFO] Removed {len(removed)} stale output file(s) from {output_dir}")
    return removed


def main():
    ap = argparse.ArgumentParser(description="Make stacked CMS-style control-region plots from a JSON config.")
    ap.add_argument("--config", required=True, help="JSON plotting config.")
    ap.add_argument("--only", action="append", default=[], help="Only plot named variables (repeatable).")
    args = ap.parse_args()

    config = load_config(args.config)
    all_variables = config["variables"]
    variables = all_variables
    if args.only:
        wanted = set(args.only)
        variables = [var for var in variables if var["name"] in wanted]
    if not variables:
        raise RuntimeError("No variables selected for plotting.")

    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    if not args.only and config.get("clean_output_dir", True):
        clean_plot_output_dir(output_dir, patterns=("*.png", "control_region_plots.root"))
    mc_processes = ordered_mc_processes(config, all_variables[0])
    payloads = []
    for variable in variables:
        try:
            payloads.append(build_plot_payload(config, variable, mc_processes))
        except RuntimeError as exc:
            if config.get("skip_missing_variables", True) and "missing required branches" in str(exc):
                print(f"[SKIP] {variable['name']}: {exc}")
                continue
            raise
    if not payloads:
        raise RuntimeError("No plot payloads could be built; all selected variables were missing or empty.")
    shared_ranges = common_y_ranges(config, payloads)

    root_out = ROOT.TFile(str(output_dir / "control_region_plots.root"), "RECREATE")
    produced = []
    keep_all = [root_out]
    for payload in payloads:
        png_path, keep = make_plot(config, payload, output_dir, shared_ranges=shared_ranges, root_out=root_out)
        produced.append(png_path)
        keep_all.extend(keep)
    root_out.Close()
    copy_outputs(
        produced,
        config.get("web_dir"),
        clean=(not args.only and config.get("clean_web_dir_on_plot", True)),
    )
    print(f"[DONE] Wrote {len(produced)} plot(s) to {output_dir}")


if __name__ == "__main__":
    main()

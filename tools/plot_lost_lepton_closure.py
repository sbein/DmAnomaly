#!/usr/bin/env python3
"""
Simulation closure plots and cached transfer factors for lost-lepton studies.

The transfer-factor parameterization is intentionally config-driven so the same
tool can move from MET to nJets, HT, or another axis without a code rewrite.
"""

import argparse
import json
import math
from array import array
from pathlib import Path

import ROOT

from plot_control_regions import (
    add_cms_labels,
    clean_plot_output_dir,
    ensure_branches,
    expand_paths,
    fold_flow_bins,
    load_config,
    make_chain,
    plot_style,
    required_branches_for_expr,
    resolve_color,
    variable_logy,
)


ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetErrorX(0)


def mc_weight(config, process):
    lumi_pb = float(config["lumi_fb"]) * 1000.0
    return process.get("weight", f"w_lumi1pb*{lumi_pb}")


def tf_variable(config):
    tf_cfg = config["transfer_factor"]
    edges = [float(edge) for edge in tf_cfg["edges"]]
    if len(edges) < 2 or sorted(edges) != edges:
        raise RuntimeError("transfer_factor.edges must be an increasing list with at least two entries")
    return {
        "name": tf_cfg["name"],
        "expr": tf_cfg.get("expr", tf_cfg["name"]),
        "title": tf_cfg.get("title", tf_cfg["name"]),
        "edges": edges,
    }


def variable_edges(variable):
    if "edges" in variable:
        return [float(edge) for edge in variable["edges"]]
    nbins = int(variable["nbins"])
    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])
    width = (xmax - xmin) / nbins
    return [xmin + idx * width for idx in range(nbins + 1)]


def make_variable_hist(chain, process, region_label, variable, weight, selection, suffix):
    expr = variable.get("expr", variable["name"])
    ensure_branches(chain, required_branches_for_expr(expr), f"{process['label']} {region_label}")
    edges = variable_edges(variable)
    hist = ROOT.TH1D(
        f"h_{process['name']}_{region_label}_{variable['name']}_{suffix}",
        "",
        len(edges) - 1,
        array("d", edges),
    )
    hist.Sumw2()
    chain.Draw(f"{expr}>>{hist.GetName()}", f"({selection})*({weight})", "goff")
    hist.SetDirectory(0)
    fold_flow_bins(hist)
    return hist


def make_uniform_hist(chain, process, region_label, variable, weight, selection, suffix):
    expr = variable.get("expr", variable["name"])
    ensure_branches(chain, required_branches_for_expr(expr), f"{process['label']} {region_label}")
    hist = ROOT.TH1D(
        f"h_{process['name']}_{region_label}_{variable['name']}_{suffix}",
        "",
        int(variable["nbins"]),
        float(variable["xmin"]),
        float(variable["xmax"]),
    )
    hist.Sumw2()
    chain.Draw(f"{expr}>>{hist.GetName()}", f"({selection})*({weight})", "goff")
    hist.SetDirectory(0)
    hist.SetTitle("")
    fold_flow_bins(hist)
    return hist


def make_plot_hist(chain, process, region_label, variable, weight, selection, suffix):
    if "edges" in variable:
        return make_variable_hist(chain, process, region_label, variable, weight, selection, suffix)
    return make_uniform_hist(chain, process, region_label, variable, weight, selection, suffix)


def tf_aligned_variable(variable, tf_var):
    expr = variable.get("expr", variable["name"])
    if expr != tf_var["expr"]:
        return variable
    aligned = dict(variable)
    aligned["edges"] = list(tf_var["edges"])
    return aligned


def clone_empty_like(hist, name):
    out = hist.Clone(name)
    out.Reset("ICESM")
    out.SetDirectory(0)
    out.SetTitle("")
    return out


def add_hists(hists, name):
    if not hists:
        raise RuntimeError(f"Cannot build {name} from no histograms")
    total = clone_empty_like(hists[0], name)
    for hist in hists:
        total.Add(hist)
    return total


def make_ratio(num, den, name):
    ratio = clone_empty_like(num, name)
    for ibin in range(1, ratio.GetNbinsX() + 1):
        n = num.GetBinContent(ibin)
        d = den.GetBinContent(ibin)
        if d <= 0:
            ratio.SetBinContent(ibin, 0.0)
            ratio.SetBinError(ibin, 0.0)
            continue
        ratio.SetBinContent(ibin, n / d)
        en = num.GetBinError(ibin)
        ed = den.GetBinError(ibin)
        rel2 = 0.0
        if n > 0:
            rel2 += (en / n) ** 2
        if d > 0:
            rel2 += (ed / d) ** 2
        ratio.SetBinError(ibin, (n / d) * math.sqrt(rel2) if rel2 > 0 else 0.0)
    return ratio


def derive_transfer_factor(sr_hist, cr_hist, name):
    return make_ratio(sr_hist, cr_hist, name)


def transfer_factor_payload(tf_hist, variable, sr_hist, cr_hist):
    bins = []
    for ibin in range(1, tf_hist.GetNbinsX() + 1):
        bins.append(
            {
                "low": float(tf_hist.GetXaxis().GetBinLowEdge(ibin)),
                "high": float(tf_hist.GetXaxis().GetBinUpEdge(ibin)),
                "value": float(tf_hist.GetBinContent(ibin)),
                "error": float(tf_hist.GetBinError(ibin)),
                "sr_yield": float(sr_hist.GetBinContent(ibin)),
                "cr_yield": float(cr_hist.GetBinContent(ibin)),
            }
        )
    return {
        "parameter": {
            "name": variable["name"],
            "expr": variable["expr"],
            "title": variable["title"],
            "edges": variable["edges"],
        },
        "bins": bins,
        "sr_total": float(sr_hist.Integral(1, sr_hist.GetNbinsX())),
        "cr_total": float(cr_hist.Integral(1, cr_hist.GetNbinsX())),
    }


def transfer_factor_expression(variable, tf_hist):
    pieces = []
    expr = variable["expr"]
    for ibin in range(1, tf_hist.GetNbinsX() + 1):
        low = tf_hist.GetXaxis().GetBinLowEdge(ibin)
        high = tf_hist.GetXaxis().GetBinUpEdge(ibin)
        value = tf_hist.GetBinContent(ibin)
        if tf_hist.GetNbinsX() == 1:
            condition = "1"
        elif ibin == 1:
            condition = f"({expr}<{high})"
        elif ibin == tf_hist.GetNbinsX():
            condition = f"({expr}>={low})"
        else:
            condition = f"(({expr}>={low})&&({expr}<{high}))"
        pieces.append(f"({condition})*({value})")
    return "(" + "+".join(pieces) + ")"


def style_target(hist, style):
    hist.SetMarkerStyle(20)
    hist.SetMarkerSize(style["data_marker_size"])
    hist.SetMarkerColor(ROOT.kBlack)
    hist.SetLineColor(ROOT.kBlack)
    hist.SetLineWidth(2)


def style_source(hist, color, line_style=1, line_width=3):
    hist.SetLineColor(color)
    hist.SetMarkerColor(color)
    hist.SetLineWidth(line_width)
    hist.SetLineStyle(line_style)
    hist.SetFillStyle(0)


def draw_tf_plot(config, process, tf_hist, variable, output_dir):
    style = plot_style(config)
    canvas = ROOT.TCanvas(f"c_tf_{process['name']}", "", 900, 900)
    canvas.SetTitle("")
    canvas.SetMargin(0.15, 0.05, 0.20, 0.12)
    tf_hist.SetTitle("")
    tf_hist.SetMarkerStyle(20)
    tf_hist.SetMarkerSize(style["data_marker_size"])
    tf_hist.SetLineColor(resolve_color(process.get("color", "#5790FC")))
    tf_hist.SetMarkerColor(resolve_color(process.get("color", "#5790FC")))
    tf_hist.GetXaxis().SetTitle(variable["title"])
    tf_hist.GetYaxis().SetTitle("0L / 1L transfer factor")
    tf_hist.GetXaxis().SetTitleSize(style["top_y_title_size"])
    tf_hist.GetYaxis().SetTitleSize(style["top_y_title_size"])
    tf_hist.GetXaxis().SetLabelSize(style["top_y_label_size"])
    tf_hist.GetYaxis().SetLabelSize(style["top_y_label_size"])
    tf_hist.GetYaxis().SetTitleOffset(style["top_y_title_offset"])
    tf_hist.GetXaxis().SetNdivisions(int(style.get("ratio_x_ndivisions", 505)))
    tf_hist.SetMinimum(0.0)
    tf_hist.SetMaximum(max(1.2, tf_hist.GetMaximum() * 1.45))
    tf_hist.Draw("E1 X0")
    latex = add_cms_labels(canvas, config.get("cms_label", "Simulation"), config["era"], float(config["lumi_fb"]), style)
    legend = ROOT.TLegend(*style["mc_legend_box"])
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(style["legend_text_size"])
    legend.AddEntry(tf_hist, process["label"], "lep")
    legend.Draw()
    out = output_dir / f"{process['name']}__transfer_factor.png"
    canvas.SaveAs(str(out))
    return [canvas, latex, legend]


def draw_comparison(config, process, variable, sr_hist, cr_raw, cr_tf, output_dir):
    style = plot_style(config)
    color = resolve_color(process.get("color", "#5790FC"))
    raw_color = ROOT.kGray + 2
    style_target(sr_hist, style)
    style_source(cr_raw, raw_color, line_style=7, line_width=3)
    style_source(cr_tf, color, line_style=1, line_width=4)

    canvas = ROOT.TCanvas(f"c_{process['name']}_{variable['name']}", "", 900, 900)
    canvas.SetTitle("")
    pad_top = ROOT.TPad(f"pad_top_{process['name']}_{variable['name']}", "", 0.0, 0.34, 1.0, 1.0)
    pad_bot = ROOT.TPad(f"pad_bot_{process['name']}_{variable['name']}", "", 0.0, 0.00, 1.0, 0.34)
    pad_top.SetMargin(0.15, 0.05, 0.03, 0.12)
    pad_bot.SetMargin(0.15, 0.05, 0.40, 0.04)
    pad_top.SetTicks(1, 1)
    pad_bot.SetTicks(1, 1)
    pad_top.Draw()
    pad_bot.Draw()

    pad_top.cd()
    logy = variable_logy(config, variable)
    if logy:
        pad_top.SetLogy()
    ymax = max(sr_hist.GetMaximum(), cr_raw.GetMaximum(), cr_tf.GetMaximum())
    ymin = max(1.0, float(variable.get("ymin", 0.1)) * 10.0) if logy else 0.0
    scale = float(variable.get("ymax_scale", 30.0 if logy else 1.45))
    sr_hist.SetMinimum(ymin)
    sr_hist.SetMaximum(max(1.0, ymax * scale))
    sr_hist.GetXaxis().SetLabelSize(0)
    sr_hist.GetYaxis().SetTitle("Events")
    sr_hist.GetYaxis().SetTitleSize(style["top_y_title_size"])
    sr_hist.GetYaxis().SetLabelSize(style["top_y_label_size"])
    sr_hist.GetYaxis().SetTitleOffset(style["top_y_title_offset"])
    sr_hist.Draw("E1 X0")
    cr_raw.Draw("HIST SAME")
    cr_tf.Draw("HIST SAME")
    sr_hist.Draw("E1 X0 SAME")

    target_legend = ROOT.TLegend(*style["data_legend_box"])
    target_legend.SetBorderSize(0)
    target_legend.SetFillStyle(0)
    target_legend.SetTextSize(style["legend_text_size"])
    target_legend.AddEntry(sr_hist, f"0L {process['label']}", "lep")
    target_legend.Draw()
    source_legend = ROOT.TLegend(*style["mc_legend_box"])
    source_legend.SetBorderSize(0)
    source_legend.SetFillStyle(0)
    source_legend.SetTextSize(style["legend_text_size"] * 0.92)
    source_legend.AddEntry(cr_raw, "1L raw", "l")
    source_legend.AddEntry(cr_tf, "1L TF", "l")
    source_legend.Draw()
    latex = add_cms_labels(pad_top, config.get("cms_label", "Simulation"), config["era"], float(config["lumi_fb"]), style)

    pad_bot.cd()
    ratio_raw = make_ratio(cr_raw, sr_hist, f"h_ratio_raw_{process['name']}_{variable['name']}")
    ratio_tf = make_ratio(cr_tf, sr_hist, f"h_ratio_tf_{process['name']}_{variable['name']}")
    ratio_raw.SetMarkerStyle(24)
    ratio_raw.SetMarkerSize(style["ratio_marker_size"] * 0.85)
    ratio_raw.SetLineColor(raw_color)
    ratio_raw.SetMarkerColor(raw_color)
    ratio_raw.SetLineStyle(7)
    ratio_tf.SetMarkerStyle(20)
    ratio_tf.SetMarkerSize(style["ratio_marker_size"])
    ratio_tf.SetLineColor(color)
    ratio_tf.SetMarkerColor(color)
    ratio_tf.GetXaxis().SetTitle(variable.get("title", variable["name"]))
    ratio_tf.GetYaxis().SetTitle("1L / 0L")
    ratio_tf.GetXaxis().SetTitleSize(style["ratio_x_title_size"])
    ratio_tf.GetYaxis().SetTitleSize(style["ratio_y_title_size"])
    ratio_tf.GetXaxis().SetLabelSize(style["ratio_x_label_size"])
    ratio_tf.GetYaxis().SetLabelSize(style["ratio_y_label_size"])
    ratio_tf.GetYaxis().SetTitleOffset(style["ratio_y_title_offset"])
    ratio_tf.GetYaxis().SetNdivisions(505)
    ratio_tf.GetXaxis().SetNdivisions(int(style.get("ratio_x_ndivisions", 505)))
    ratio_tf.SetMinimum(float(variable.get("ratio_min", 0.0)))
    ratio_tf.SetMaximum(float(variable.get("ratio_max", 2.0)))
    ratio_tf.Draw("E1 X0")
    ratio_raw.Draw("E1 X0 SAME")
    line = ROOT.TLine(variable_edges(variable)[0], 1.0, variable_edges(variable)[-1], 1.0)
    line.SetLineStyle(2)
    line.SetLineColor(ROOT.kGray + 2)
    line.Draw()

    out = output_dir / f"{process['name']}__{variable['name']}.png"
    canvas.SaveAs(str(out))
    return [canvas, pad_top, pad_bot, target_legend, source_legend, latex, ratio_raw, ratio_tf, line]


def process_chains(config):
    out = {}
    for process in config["processes"]:
        _, sr_chain = make_chain(expand_paths(process["sr_files"]), preferred_tree=config.get("tree_name"))
        _, cr_chain = make_chain(expand_paths(process["cr_files"]), preferred_tree=config.get("tree_name"))
        out[process["name"]] = {"process": process, "sr": sr_chain, "cr": cr_chain}
    return out


def combined_process(config, chains):
    combined = config.get("combined_process")
    if not combined:
        return None
    missing = [name for name in combined["components"] if name not in chains]
    if missing:
        raise RuntimeError(f"combined_process references unknown components: {missing}")
    return combined


def main():
    ap = argparse.ArgumentParser(description="Lost-lepton closure plots with configurable transfer factors.")
    ap.add_argument("--config", default="configs/lost_lepton_closure_2024.json")
    ap.add_argument("--onlyProcess", action="append", default=[])
    ap.add_argument("--only", action="append", default=[], help="Restrict plots to named variables.")
    args = ap.parse_args()

    config = load_config(args.config)
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    if not args.only and not args.onlyProcess and config.get("clean_output_dir", True):
        clean_plot_output_dir(output_dir, patterns=("*.png", "transfer_factors.json"))
    selection = config.get("selection", "1")
    tf_var = tf_variable(config)
    variables = [
        tf_aligned_variable(var, tf_var)
        for var in config["variables"]
        if not args.only or var["name"] in set(args.only)
    ]
    if not variables:
        raise RuntimeError("No variables selected for plotting.")

    chains = process_chains(config)
    keep = []
    cache = {}
    tf_hists = {}

    for name, entry in chains.items():
        process = entry["process"]
        sr_hist = make_variable_hist(entry["sr"], process, "sr", tf_var, mc_weight(config, process), selection, "tf")
        cr_hist = make_variable_hist(entry["cr"], process, "cr", tf_var, mc_weight(config, process), selection, "tf")
        tf_hist = derive_transfer_factor(sr_hist, cr_hist, f"h_tf_{name}")
        tf_hists[name] = tf_hist
        cache[name] = transfer_factor_payload(tf_hist, tf_var, sr_hist, cr_hist)
        keep.extend([sr_hist, cr_hist, tf_hist])

    combo = combined_process(config, chains)
    if combo:
        component_names = combo["components"]
        sr_total = add_hists(
            [make_variable_hist(chains[name]["sr"], chains[name]["process"], "sr", tf_var, mc_weight(config, chains[name]["process"]), selection, f"tf_{combo['name']}") for name in component_names],
            f"h_{combo['name']}_sr_tf",
        )
        cr_total = add_hists(
            [make_variable_hist(chains[name]["cr"], chains[name]["process"], "cr", tf_var, mc_weight(config, chains[name]["process"]), selection, f"tf_{combo['name']}") for name in component_names],
            f"h_{combo['name']}_cr_tf",
        )
        tf_hists[combo["name"]] = derive_transfer_factor(sr_total, cr_total, f"h_tf_{combo['name']}")
        cache[combo["name"]] = transfer_factor_payload(tf_hists[combo["name"]], tf_var, sr_total, cr_total)
        keep.extend([sr_total, cr_total, tf_hists[combo["name"]]])

    requested = set(args.onlyProcess)
    processes_to_draw = [entry["process"] for entry in chains.values() if not requested or entry["process"]["name"] in requested]
    if combo and (not requested or combo["name"] in requested):
        processes_to_draw.append(combo)

    for process in processes_to_draw:
        tf_hist = tf_hists[process["name"]]
        keep.extend(draw_tf_plot(config, process, tf_hist, tf_var, output_dir))
        tf_expr = transfer_factor_expression(tf_var, tf_hist)
        for variable in variables:
            if process["name"] in chains:
                entry = chains[process["name"]]
                weight = mc_weight(config, process)
                sr_hist = make_plot_hist(entry["sr"], process, "sr", variable, weight, selection, "raw")
                cr_raw = make_plot_hist(entry["cr"], process, "cr", variable, weight, selection, "raw")
                cr_tf = make_plot_hist(entry["cr"], process, "cr", variable, f"({weight})*({tf_expr})", selection, "tfweighted")
            else:
                components = process["components"]
                sr_hist = add_hists(
                    [
                        make_plot_hist(chains[name]["sr"], chains[name]["process"], "sr", variable, mc_weight(config, chains[name]["process"]), selection, f"raw_{process['name']}")
                        for name in components
                    ],
                    f"h_{process['name']}_sr_{variable['name']}",
                )
                cr_raw = add_hists(
                    [
                        make_plot_hist(chains[name]["cr"], chains[name]["process"], "cr", variable, mc_weight(config, chains[name]["process"]), selection, f"raw_{process['name']}")
                        for name in components
                    ],
                    f"h_{process['name']}_cr_{variable['name']}",
                )
                cr_tf = add_hists(
                    [
                        make_plot_hist(chains[name]["cr"], chains[name]["process"], "cr", variable, f"({mc_weight(config, chains[name]['process'])})*({tf_expr})", selection, f"tfweighted_{process['name']}")
                        for name in components
                    ],
                    f"h_{process['name']}_cr_tfweighted_{variable['name']}",
                )

            keep.extend([sr_hist, cr_raw, cr_tf])
            keep.extend(
                draw_comparison(
                    config,
                    process,
                    variable,
                    sr_hist,
                    cr_raw,
                    cr_tf,
                    output_dir,
                )
            )

    with open(output_dir / "transfer_factors.json", "w") as fp:
        json.dump(cache, fp, indent=2, sort_keys=True)
        fp.write("\n")

    print(f"[DONE] Wrote lost-lepton closure plots and transfer_factors.json in {output_dir}")


if __name__ == "__main__":
    main()

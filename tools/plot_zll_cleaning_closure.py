#!/usr/bin/env python3
"""
MC closure test for the cleaned Z->ll proxy of Z->nunu.

The script treats cleaned DY->mumu MC as the proxy sample, applies one global
normalization correction in MC, and compares proxy shapes against the direct
Z->nunu MC target.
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
    expand_paths,
    fold_flow_bins,
    has_branch,
    make_chain,
    plot_style,
    required_branches_for_expr,
    resolve_color,
    variable_logy,
)


ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetErrorX(0)


def load_config(path):
    with open(path) as fp:
        return json.load(fp)


def lumi_weight(config, sample):
    lumi_pb = float(config["lumi_fb"]) * 1000.0
    return sample.get("weight", f"w_lumi1pb*{lumi_pb}")


def variable_edges(variable):
    if "edges" in variable:
        return [float(edge) for edge in variable["edges"]]
    nbins = int(variable["nbins"])
    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])
    return [xmin + idx * (xmax - xmin) / nbins for idx in range(nbins + 1)]


def normalization_variable(config):
    norm_cfg = config["normalization"]
    edges = [float(edge) for edge in norm_cfg["edges"]]
    return {
        "name": norm_cfg["name"],
        "expr": norm_cfg.get("expr", norm_cfg["name"]),
        "title": norm_cfg.get("title", norm_cfg["name"]),
        "edges": edges,
        "fallback_exprs": norm_cfg.get("fallback_exprs", []),
    }


def expression_candidates(variable):
    out = []
    if "expr" in variable:
        out.append(variable["expr"])
    out.append(variable["name"])
    out.extend(variable.get("fallback_exprs", []))
    deduped = []
    for expr in out:
        if expr not in deduped:
            deduped.append(expr)
    return deduped


def missing_branches(chain, expr):
    return [branch for branch in required_branches_for_expr(expr) if branch and not has_branch(chain, branch)]


def common_expression(target_chain, proxy_chain, variable):
    for expr in expression_candidates(variable):
        if not missing_branches(target_chain, expr) and not missing_branches(proxy_chain, expr):
            return expr
    return None


def with_common_expr(target_chain, proxy_chain, variable):
    expr = common_expression(target_chain, proxy_chain, variable)
    if expr is None:
        print(f"[SKIP] {variable['name']}: no common available expression from {expression_candidates(variable)}")
        return None
    out = dict(variable)
    out["expr"] = expr
    return out


def make_hist(chain, sample, sample_role, variable, weight, selection, suffix):
    expr = variable.get("expr", variable["name"])
    edges = variable_edges(variable)
    hist = ROOT.TH1D(
        f"h_{sample_role}_{sample['name']}_{variable['name']}_{suffix}",
        "",
        len(edges) - 1,
        array("d", edges),
    )
    hist.Sumw2()
    chain.Draw(f"{expr}>>{hist.GetName()}", f"({selection})*({weight})", "goff")
    hist.SetDirectory(0)
    hist.SetTitle("")
    fold_flow_bins(hist)
    return hist


def clone_empty_like(hist, name):
    out = hist.Clone(name)
    out.Reset("ICESM")
    out.SetDirectory(0)
    out.SetTitle("")
    return out


def make_ratio(num, den, name):
    ratio = clone_empty_like(num, name)
    for ibin in range(1, ratio.GetNbinsX() + 1):
        n = num.GetBinContent(ibin)
        d = den.GetBinContent(ibin)
        if d <= 0:
            ratio.SetBinContent(ibin, 0.0)
            ratio.SetBinError(ibin, 0.0)
            continue
        value = n / d
        ratio.SetBinContent(ibin, value)
        rel2 = 0.0
        if n > 0:
            rel2 += (num.GetBinError(ibin) / n) ** 2
        if d > 0:
            rel2 += (den.GetBinError(ibin) / d) ** 2
        ratio.SetBinError(ibin, value * math.sqrt(rel2) if rel2 > 0 else 0.0)
    return ratio


def normalization_payload(variable, target_hist, proxy_hist, scale):
    return {
        "normalization_variable": variable,
        "target_total": float(target_hist.Integral(1, target_hist.GetNbinsX())),
        "proxy_total": float(proxy_hist.Integral(1, proxy_hist.GetNbinsX())),
        "proxy_scale": float(scale),
    }


def style_target(hist, style):
    hist.SetMarkerStyle(20)
    hist.SetMarkerSize(style["data_marker_size"])
    hist.SetMarkerColor(ROOT.kBlack)
    hist.SetLineColor(ROOT.kBlack)
    hist.SetLineWidth(2)


def style_proxy(hist, color):
    hist.SetLineColor(color)
    hist.SetMarkerColor(color)
    hist.SetLineWidth(4)
    hist.SetFillStyle(0)


def draw_comparison(config, variable, target_hist, proxy_hist, output_dir, proxy_label, scale):
    style = plot_style(config)
    color = resolve_color(config["proxy"].get("color", "#F89C20"))
    style_target(target_hist, style)
    style_proxy(proxy_hist, color)

    canvas = ROOT.TCanvas(f"c_zll_{variable['name']}", "", 900, 900)
    canvas.SetTitle("")
    pad_top = ROOT.TPad(f"pad_top_zll_{variable['name']}", "", 0.0, 0.34, 1.0, 1.0)
    pad_bot = ROOT.TPad(f"pad_bot_zll_{variable['name']}", "", 0.0, 0.00, 1.0, 0.34)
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
    ymax = max(target_hist.GetMaximum(), proxy_hist.GetMaximum())
    ymin = max(1.0, float(variable.get("ymin", 0.1)) * 10.0) if logy else 0.0
    target_hist.SetMinimum(ymin)
    target_hist.SetMaximum(max(1.0, ymax * float(variable.get("ymax_scale", 30.0 if logy else 1.45))))
    target_hist.GetXaxis().SetLabelSize(0)
    target_hist.GetYaxis().SetTitle("Events")
    target_hist.GetYaxis().SetTitleSize(style["top_y_title_size"])
    target_hist.GetYaxis().SetLabelSize(style["top_y_label_size"])
    target_hist.GetYaxis().SetTitleOffset(style["top_y_title_offset"])
    target_hist.Draw("E1 X0")
    proxy_hist.Draw("HIST SAME")

    left_legend = ROOT.TLegend(*style["data_legend_box"])
    left_legend.SetBorderSize(0)
    left_legend.SetFillStyle(0)
    left_legend.SetTextSize(style["legend_text_size"])
    left_legend.AddEntry(target_hist, config["target"]["label"], "lep")
    left_legend.Draw()
    right_legend = ROOT.TLegend(*config.get("proxy_legend_box", style["mc_legend_box"]))
    right_legend.SetBorderSize(0)
    right_legend.SetFillStyle(0)
    right_legend.SetTextSize(float(config.get("proxy_legend_text_size", style["legend_text_size"] * 0.86)))
    proxy_legend_label = config["proxy"].get("legend_label", proxy_label)
    if config.get("show_proxy_scale_in_legend", True):
        proxy_legend_label = f"{proxy_legend_label} #times {scale:.3g}"
    right_legend.AddEntry(proxy_hist, proxy_legend_label, "l")
    right_legend.Draw()
    latex = add_cms_labels(pad_top, config.get("cms_label", "Simulation"), config["era"], float(config["lumi_fb"]), style)

    pad_bot.cd()
    ratio = make_ratio(proxy_hist, target_hist, f"h_ratio_zll_{variable['name']}")
    ratio.SetMarkerStyle(20)
    ratio.SetMarkerSize(style["ratio_marker_size"])
    ratio.SetLineColor(color)
    ratio.SetMarkerColor(color)
    ratio.GetXaxis().SetTitle(variable.get("title", variable["name"]))
    ratio.GetYaxis().SetTitle("Proxy / Target")
    ratio.GetXaxis().SetTitleSize(style["ratio_x_title_size"])
    ratio.GetYaxis().SetTitleSize(style["ratio_y_title_size"])
    ratio.GetXaxis().SetLabelSize(style["ratio_x_label_size"])
    ratio.GetYaxis().SetLabelSize(style["ratio_y_label_size"])
    ratio.GetYaxis().SetTitleOffset(style["ratio_y_title_offset"])
    ratio.GetYaxis().SetNdivisions(505)
    ratio.GetXaxis().SetNdivisions(int(style.get("ratio_x_ndivisions", 505)))
    ratio.SetMinimum(float(variable.get("ratio_min", config.get("ratio_min", 0.8))))
    ratio.SetMaximum(float(variable.get("ratio_max", config.get("ratio_max", 1.2))))
    ratio.Draw("E1 X0")
    line = ROOT.TLine(variable_edges(variable)[0], 1.0, variable_edges(variable)[-1], 1.0)
    line.SetLineStyle(2)
    line.SetLineColor(ROOT.kGray + 2)
    line.Draw()

    out = output_dir / f"zll_cleaning__{variable['name']}.png"
    canvas.SaveAs(str(out))
    return [canvas, pad_top, pad_bot, left_legend, right_legend, latex, ratio, line]


def main():
    ap = argparse.ArgumentParser(description="Z(ll cleaned)->Z(nunu) MC closure plots.")
    ap.add_argument("--config", default="configs/zll_cleaning_closure_2024.json")
    ap.add_argument("--only", action="append", default=[], help="Restrict plots to named variables.")
    args = ap.parse_args()

    config = load_config(args.config)
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    if not args.only and config.get("clean_output_dir", True):
        clean_plot_output_dir(output_dir, patterns=("*.png", "normalization.json", "transfer_factors.json"))

    _, target_chain = make_chain(expand_paths(config["target"]["files"]), preferred_tree=config.get("tree_name"))
    _, proxy_chain = make_chain(expand_paths(config["proxy"]["files"]), preferred_tree=config.get("tree_name"))
    selection = config.get("selection", "1")
    target_weight = lumi_weight(config, config["target"])
    proxy_weight = lumi_weight(config, config["proxy"])

    norm_var = with_common_expr(target_chain, proxy_chain, normalization_variable(config))
    if norm_var is None:
        raise RuntimeError("Normalization variable is not available in both target and proxy chains")
    target_norm = make_hist(target_chain, config["target"], "target", norm_var, target_weight, selection, "norm")
    proxy_norm = make_hist(proxy_chain, config["proxy"], "proxy", norm_var, proxy_weight, selection, "norm")
    target_total = target_norm.Integral(1, target_norm.GetNbinsX())
    proxy_total = proxy_norm.Integral(1, proxy_norm.GetNbinsX())
    proxy_scale = target_total / proxy_total if proxy_total > 0 else 0.0
    print(
        f"[INFO] Global proxy normalization from {norm_var['name']} ({norm_var['expr']}): "
        f"target={target_total:.6g}, proxy={proxy_total:.6g}, scale={proxy_scale:.6g}"
    )

    keep = [target_norm, proxy_norm]

    wanted = set(args.only)
    produced = []
    for variable in config["variables"]:
        if wanted and variable["name"] not in wanted:
            continue
        variable = with_common_expr(target_chain, proxy_chain, variable)
        if variable is None:
            continue
        target_hist = make_hist(target_chain, config["target"], "target", variable, target_weight, selection, "raw")
        proxy_hist = make_hist(proxy_chain, config["proxy"], "proxy", variable, proxy_weight, selection, "normalized")
        proxy_hist.Scale(proxy_scale)
        keep.extend([target_hist, proxy_hist])
        keep.extend(draw_comparison(config, variable, target_hist, proxy_hist, output_dir, config["proxy"]["label"], proxy_scale))
        produced.append(output_dir / f"zll_cleaning__{variable['name']}.png")

    payload = normalization_payload(norm_var, target_norm, proxy_norm, proxy_scale)
    with open(output_dir / "normalization.json", "w") as fp:
        json.dump(payload, fp, indent=2, sort_keys=True)
        fp.write("\n")
    print(f"[DONE] Wrote {len(produced)} Zll-cleaning closure comparison plot(s) to {output_dir}")


if __name__ == "__main__":
    main()

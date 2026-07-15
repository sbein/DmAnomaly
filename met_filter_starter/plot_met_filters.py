#!/usr/bin/env python3

import glob
import sys
from pathlib import Path

import ROOT


# Plot input/output configuration.
INPUT_ROOTS = sys.argv[1:] or ["met_filter_hists.root"]
OUTPUT_DIR = "met_filter_plots"
LUMI_LABEL = "3.8 fb^{-1}"
ENERGY_LABEL = "13.6 TeV"
NORMALIZE_PASS_ALL_TO_FAIL_STACK = True

# Match the category order used by make_met_filter_hists.py.
FILTER_PRIORITY = [
    "Flag_HBHENoiseFilter",
    "Flag_HBHENoiseIsoFilter",
    "Flag_eeBadScFilter",
    "Flag_BadPFMuonFilter",
    "Flag_BadPFMuonDzFilter",
    "Flag_ecalBadCalibFilter",
    "Flag_goodVertices",
    "Flag_EcalDeadCellTriggerPrimitiveFilter",
    "Flag_hfNoisyHitsFilter",
    "Flag_globalSuperTightHalo2016Filter",
]

# Short labels keep the legend readable in small tiles.
FILTER_LABELS = {
    "Flag_goodVertices": "Good vtx",
    "Flag_globalSuperTightHalo2016Filter": "Halo2016",
    "Flag_HBHENoiseFilter": "HBHE noise",
    "Flag_HBHENoiseIsoFilter": "HBHE iso",
    "Flag_EcalDeadCellTriggerPrimitiveFilter": "ECAL dead",
    "Flag_BadPFMuonFilter": "BadPFmu",
    "Flag_BadPFMuonDzFilter": "BadPFmuDZ",
    "Flag_ecalBadCalibFilter": "ECAL calib",
    "Flag_hfNoisyHitsFilter": "HF noisy",
    "Flag_eeBadScFilter": "EE bad SC",
}

# Muted CMS-friendly color palette.
PALETTE = [
    "#5790FC",
    "#F89C20",
    "#E42536",
    "#964A8B",
    "#9C9CA1",
    "#7A21DD",
    "#92DADD",
    "#1A85FF",
    "#D41159",
    "#40B0A6",
]

# Axis titles for each histogram written by the event loop.
VARIABLES = [
    ("hardMET_pt", "hard E_{T}^{miss} [GeV]"),
    ("TradMET_pt", "TradMET [GeV]"),
    ("HT", "H_{T} [GeV]"),
    ("HT5", "H_{T}(|#eta|<5) [GeV]"),
    ("nJetSelected", "N_{jets}"),
    ("HT_over_hardMET", "H_{T} / hard E_{T}^{miss}"),
    ("HT5_over_HT", "H_{T}(|#eta|<5) / H_{T}"),
    ("MinMT_hardMET", "MinMT(j, hard E_{T}^{miss}) [GeV]"),
    ("MinMT_TradMET", "MinMT(j, TradMET) [GeV]"),
    ("hardMET_minus_TradMET", "hard E_{T}^{miss} - TradMET [GeV]"),
    ("Jet1_pt", "p_{T}(j_{1}) [GeV]"),
    ("Jet1_eta", "#eta(j_{1})"),
    ("Jet1_dphi", "#Delta#phi(j_{1}, hard E_{T}^{miss})"),
    ("Jet2_pt", "p_{T}(j_{2}) [GeV]"),
    ("Jet2_eta", "#eta(j_{2})"),
    ("Jet2_dphi", "#Delta#phi(j_{2}, hard E_{T}^{miss})"),
    ("Jet3_pt", "p_{T}(j_{3}) [GeV]"),
    ("Jet3_eta", "#eta(j_{3})"),
    ("Jet3_dphi", "#Delta#phi(j_{3}, hard E_{T}^{miss})"),
    ("Jet4_pt", "p_{T}(j_{4}) [GeV]"),
    ("Jet4_eta", "#eta(j_{4})"),
    ("Jet4_dphi", "#Delta#phi(j_{4}, hard E_{T}^{miss})"),
]


def expanded_inputs():
    # Accept either explicit files or quoted/unquoted shell-style globs.
    paths = []
    for item in INPUT_ROOTS:
        matches = sorted(glob.glob(item))
        paths.extend(matches if matches else [item])
    return paths


def clone_hist(root_file, name):
    # Detach histograms from their input file.
    hist = root_file.Get(name)
    if not hist:
        return None
    clone = hist.Clone(name + "_clone")
    clone.SetDirectory(0)
    return clone


def load_hist(name):
    # Add together the same histogram from one or more input ROOT files.
    merged = None
    for path in expanded_inputs():
        root_file = ROOT.TFile.Open(path)
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Could not open {path}")
        hist = clone_hist(root_file, name)
        root_file.Close()
        if hist is None:
            continue
        if merged is None:
            merged = hist
        else:
            merged.Add(hist)
    return merged


def style_axis(hist):
    # Use intentionally large labels for web tiles and presentation slides.
    hist.SetTitle("")
    hist.GetXaxis().SetTitleSize(0.064)
    hist.GetYaxis().SetTitleSize(0.064)
    hist.GetXaxis().SetLabelSize(0.056)
    hist.GetYaxis().SetLabelSize(0.056)
    hist.GetXaxis().SetTitleOffset(1.02)
    hist.GetYaxis().SetTitleOffset(0.82)
    hist.GetYaxis().SetTitle("Events")


def draw_labels():
    # Draw compact CMS labels above the frame.
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(62)
    latex.SetTextSize(0.062)
    latex.DrawLatex(0.14, 0.945, "CMS")
    latex.SetTextFont(52)
    latex.SetTextSize(0.050)
    latex.DrawLatex(0.245, 0.945, "Preliminary")
    latex.SetTextFont(42)
    latex.SetTextSize(0.047)
    latex.DrawLatex(0.14, 0.905, LUMI_LABEL)
    latex.SetTextAlign(31)
    latex.DrawLatex(0.96, 0.905, ENERGY_LABEL)


def draw_plot(var_name, axis_title):
    # Build one stacked plot for a single variable.
    pass_all = load_hist(f"pass_all__{var_name}")
    components = []
    for filter_name in FILTER_PRIORITY:
        hist = load_hist(f"{filter_name}__{var_name}")
        if hist and hist.Integral() > 0.0:
            components.append((filter_name, hist))
    if not components and (not pass_all or pass_all.Integral() <= 0.0):
        return

    fail_integral = sum(hist.Integral() for _name, hist in components)
    if pass_all and NORMALIZE_PASS_ALL_TO_FAIL_STACK and pass_all.Integral() > 0.0 and fail_integral > 0.0:
        pass_all.Scale(fail_integral / pass_all.Integral())

    components.sort(key=lambda item: item[1].Integral())
    canvas = ROOT.TCanvas(f"c_{var_name}", "", 900, 760)
    canvas.SetLogy(True)
    canvas.SetLeftMargin(0.14)
    canvas.SetRightMargin(0.04)
    canvas.SetTopMargin(0.10)
    canvas.SetBottomMargin(0.14)

    stack = ROOT.THStack(f"stack_{var_name}", "")
    legend = ROOT.TLegend(0.20, 0.73, 0.95, 0.88)
    legend.SetNColumns(3)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.040)

    for index, (filter_name, hist) in enumerate(components):
        color = ROOT.TColor.GetColor(PALETTE[index % len(PALETTE)])
        hist.SetFillColor(color)
        hist.SetLineColor(ROOT.kBlack)
        hist.SetLineWidth(1)
        stack.Add(hist)
        legend.AddEntry(hist, FILTER_LABELS.get(filter_name, filter_name), "f")

    if components:
        stack.Draw("HIST")
        frame = stack.GetHistogram()
    else:
        pass_all.Draw("AXIS")
        frame = pass_all
    frame.GetXaxis().SetTitle(axis_title)
    style_axis(frame)

    ymax = max([hist.GetMaximum() for _name, hist in components] + ([pass_all.GetMaximum()] if pass_all else [0.0]))
    frame.SetMinimum(0.5)
    frame.SetMaximum(max(50.0, ymax * 500.0))

    if pass_all:
        pass_all.SetMarkerStyle(20)
        pass_all.SetMarkerSize(1.55)
        pass_all.SetLineColor(ROOT.kBlack)
        pass_all.SetMarkerColor(ROOT.kBlack)
        pass_all.Draw("E0 SAME")

    data_leg = ROOT.TLegend(0.67, 0.89, 0.95, 0.965)
    data_leg.SetBorderSize(0)
    data_leg.SetFillStyle(0)
    data_leg.SetTextSize(0.046)
    if pass_all:
        data_leg.AddEntry(pass_all, "pass all filters", "lep")
        data_leg.Draw()
    legend.Draw()
    draw_labels()

    Path(OUTPUT_DIR).mkdir(parents=True, exist_ok=True)
    canvas.SaveAs(str(Path(OUTPUT_DIR) / f"{var_name}.png"))
    canvas.SaveAs(str(Path(OUTPUT_DIR) / f"{var_name}.pdf"))


def main():
    # Draw every configured variable.
    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetErrorX(0)
    for var_name, axis_title in VARIABLES:
        draw_plot(var_name, axis_title)
    print(f"[DONE] Wrote plots under {OUTPUT_DIR}")


if __name__ == "__main__":
    main()

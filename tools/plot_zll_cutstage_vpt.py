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


DEFAULT_YEAR = "2024"
DEFAULT_BIN_LABELS = ["200to400", "400to600", "600"]
DEFAULT_BIN_WIDTH_GEV = 50.0
DEFAULT_XMAX_GEV = 1200.0

STAGES = [
    ("raw", "raw"),
    ("lumi", "lumi"),
    ("eventFilters", "MET filters"),
    ("veryLooseMuons", "DY: #geq2 loose-ID #mu"),
    ("region", "0L / OS #mu#mu mass"),
    ("dyClean", "clean #mu#mu"),
    ("cleanedJetID", "JetID"),
    ("preselection", "H_{T}^{miss}>250, H_{T}>100"),
    ("trigger", "MET trigger"),
    ("leadJet100", "j_{1}>100"),
    ("leadJet250", "j_{1}>250"),
]

STAGE_NAME_PREFIX = {stage: f"{idx:02d}{stage}" for idx, (stage, _) in enumerate(STAGES)}

EDGES = np.arange(0.0, DEFAULT_XMAX_GEV + DEFAULT_BIN_WIDTH_GEV, DEFAULT_BIN_WIDTH_GEV, dtype=float)

FALLBACK_XSEC_PB = {
    "2024": {
        "Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8": 13.76,
        "Zto2Nu-2Jets_Bin-2J-PTNuNu-400to600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8": 0.775,
        "Zto2Nu-2Jets_Bin-2J-PTNuNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8": 0.1304,
        "DYto2L-2Jets_Bin-2J-MLL-50-PTLL-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8": 6.9488,
        "DYto2L-2Jets_Bin-2J-MLL-50-PTLL-400to600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8": 0.391375,
        "DYto2L-2Jets_Bin-2J-MLL-50-PTLL-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8": 0.065852,
    }
}


def safe_label(path):
    return path.strip("/").replace("/", "_")


def stage_output_name(stage):
    return STAGE_NAME_PREFIX.get(stage, stage)


def primary_name(sample, bin_label):
    if sample == "z":
        return f"Zto2Nu-2Jets_Bin-2J-PTNuNu-{bin_label}_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"
    if sample == "dy":
        return f"DYto2L-2Jets_Bin-2J-MLL-50-PTLL-{bin_label}_TuneCP5_13p6TeV_amcatnloFXFX-pythia8"
    raise ValueError(sample)


def load_xsec_map():
    src_dir = Path(__file__).resolve().parents[1]
    if str(src_dir) not in sys.path:
        sys.path.insert(0, str(src_dir))
    try:
        import samples

        return samples.xsec_pb
    except Exception:
        return FALLBACK_XSEC_PB


def xsec_pb_for(sample, bin_label, year, xsec_map):
    primary = primary_name(sample, bin_label)
    try:
        return float(xsec_map[year][primary])
    except KeyError as exc:
        raise RuntimeError(f"Missing xsec_pb entry for year={year}, primary={primary}") from exc


def discover_files(skim_base, bin_label, sample):
    if sample == "z":
        pattern = (
            f"{skim_base}/smallchunks/"
            f"Zto2Nu-2Jets_Bin-2J-PTNuNu-{bin_label}_*_NANOAODSIM__sr0l/skim_*.root"
        )
    elif sample == "dy":
        pattern = (
            f"{skim_base}/smallchunks/"
            f"DYto2L-2Jets_Bin-2J-MLL-50-PTLL-{bin_label}_*_NANOAODSIM__cr2l_mumu/skim_*.root"
        )
    else:
        raise ValueError(sample)
    return sorted(glob.glob(pattern))


def fold_hist(values, weights, edges):
    if len(values) == 0:
        return np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    clipped = np.clip(values, edges[0] + 1e-6, edges[-1] - 1e-6)
    contents, _ = np.histogram(clipped, bins=edges, weights=weights)
    sumw2, _ = np.histogram(clipped, bins=edges, weights=weights * weights)
    return contents.astype(float), np.sqrt(sumw2.astype(float))


def read_stage_hist(files, stage, signed=False, event_weight=1.0):
    branch = f"passStage_{stage}"
    contents = np.zeros(len(EDGES) - 1, dtype=float)
    errors2 = np.zeros(len(EDGES) - 1, dtype=float)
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
                needed = ["genBosonPt", branch]
                if signed:
                    needed.append("genWeightSign")
                missing = [name for name in needed if name not in tree.keys()]
                if missing:
                    failed.append(path)
                    continue
                arrs = tree.arrays(needed, library="np")
        except Exception:
            failed.append(path)
            continue
        keep = arrs[branch].astype(bool) & (arrs["genBosonPt"] > 0)
        values = arrs["genBosonPt"][keep].astype(float)
        weights = arrs["genWeightSign"][keep].astype(float) if signed else np.ones(len(values), dtype=float)
        weights = weights * float(event_weight)
        h, e = fold_hist(values, weights, EDGES)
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


def empty_payload():
    return {
        "contents": np.zeros(len(EDGES) - 1, dtype=float),
        "errors": np.zeros(len(EDGES) - 1, dtype=float),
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


def raw_denominator(files, signed):
    raw = read_stage_hist(files, "raw", signed=signed, event_weight=1.0)
    denominator = float(np.sum(raw["contents"]))
    if abs(denominator) < 1e-12:
        raise RuntimeError("Raw diagnostic denominator is zero; cannot build xsec-stitched histogram.")
    return denominator, raw


def read_stitched_stage_hist(skim_base, sample, bin_labels, stage, signed, year, xsec_map):
    combined = empty_payload()
    for bin_label in bin_labels:
        files = discover_files(skim_base, bin_label, sample)
        if not files:
            raise RuntimeError(f"No diagnostic files found for sample={sample}, bin={bin_label}, skimBase={skim_base}")
        xsec = xsec_pb_for(sample, bin_label, year, xsec_map)
        denominator, raw = raw_denominator(files, signed=signed)
        scale = xsec / denominator
        payload = read_stage_hist(files, stage, signed=signed, event_weight=scale)
        add_payload(combined, payload)
        combined["components"][bin_label] = {
            "primary": primary_name(sample, bin_label),
            "xsec_pb": xsec,
            "raw_denominator": denominator,
            "event_weight": scale,
            "n_raw": raw["n_pass"],
            "n_pass": payload["n_pass"],
            "n_files": payload["n_files"],
            "weighted_integral": float(np.sum(payload["contents"])),
        }
    combined["weighted_integral"] = float(np.sum(combined["contents"]))
    return combined


def to_root_hist(ROOT, name, payload):
    hist = ROOT.TH1D(name, "", len(EDGES) - 1, array("d", EDGES.tolist()))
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


def draw_stage(ROOT, z_payload, dy_payload, stage, stage_label, output_label, subtitle, signed, out_dir):
    z = to_root_hist(ROOT, f"z_{stage}_{signed}", z_payload)
    dy = to_root_hist(ROOT, f"dy_{stage}_{signed}", dy_payload)
    z_total = normalize(z)
    dy_total = normalize(dy)

    z.SetLineColor(ROOT.kAzure + 2)
    z.SetMarkerColor(ROOT.kAzure + 2)
    z.SetMarkerStyle(20)
    z.SetMarkerSize(1.65)
    z.SetLineWidth(4)
    z.SetLineStyle(1)
    dy.SetLineColor(ROOT.kOrange + 7)
    dy.SetMarkerColor(ROOT.kOrange + 7)
    dy.SetMarkerStyle(25)
    dy.SetMarkerSize(1.65)
    dy.SetLineWidth(4)
    dy.SetLineStyle(2)

    mode = "xsecSigned" if signed else "xsecWeighted"
    canvas = ROOT.TCanvas(f"c_{stage}_{mode}", "", 900, 900)
    top = ROOT.TPad(f"top_{stage}_{mode}", "", 0.0, 0.32, 1.0, 1.0)
    bot = ROOT.TPad(f"bot_{stage}_{mode}", "", 0.0, 0.00, 1.0, 0.32)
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

    legend = ROOT.TLegend(0.40, 0.64, 0.94, 0.86)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.048)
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
    stage_text = f"{subtitle}; new: {stage_label}"
    if len(stage_text) > 95:
        latex.SetTextSize(0.036)
    elif len(stage_text) > 75:
        latex.SetTextSize(0.042)
    else:
        latex.SetTextSize(0.050)
    latex.DrawLatex(0.16, 0.872, stage_text)

    bot.cd()
    ratio = ratio_hist(ROOT, dy, z, f"ratio_{stage}_{mode}")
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
    ratio.GetXaxis().SetTitle("generator-level V p_{T} [GeV]")
    ratio.GetXaxis().SetTitleSize(0.098)
    ratio.GetXaxis().SetLabelSize(0.080)
    ratio.Draw("E1 X0")
    line = ROOT.TLine(ratio.GetXaxis().GetXmin(), 1.0, ratio.GetXaxis().GetXmax(), 1.0)
    line.SetLineStyle(2)
    line.Draw("SAME")

    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"Vpt_{output_label}_{stage_output_name(stage)}_{mode}.png"
    canvas.SaveAs(str(out_path))
    return out_path, {"z_integral": z_total, "dy_integral": dy_total}


def publish(out_dir, web_dir, whiphtml):
    if web_dir.exists():
        shutil.rmtree(web_dir)
    web_dir.mkdir(parents=True, exist_ok=True)
    for png in sorted(out_dir.glob("*.png")):
        shutil.copy2(png, web_dir / png.name)
    for extra in sorted(out_dir.glob("*.json")):
        shutil.copy2(extra, web_dir / extra.name)
    if whiphtml:
        subprocess.run([sys.executable, whiphtml, str(web_dir / "*.png")], check=True)


def parse_bin_labels(args):
    raw = args.binLabels or args.binLabel
    if not raw:
        return list(DEFAULT_BIN_LABELS)
    labels = [item.strip() for item in raw.split(",") if item.strip()]
    if not labels:
        raise RuntimeError("No valid pT bin labels were provided.")
    return labels


def output_token(bin_labels):
    if len(bin_labels) == 1:
        return bin_labels[0]
    return "stitched"


def pretty_bin_label(label):
    if "to" in label:
        return label.replace("to", "-")
    return f"{label}+"


def output_subtitle(bin_labels):
    pretty = ", ".join(pretty_bin_label(label) for label in bin_labels)
    if len(bin_labels) == 1:
        return f"p_{{T}}^{{V}}: {pretty} GeV"
    return f"p_{{T}}^{{V}}: {pretty} GeV (#sigma)"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binLabel", default="", help="Single generator pT bin label, e.g. 200to400 or 400to600.")
    parser.add_argument("--binLabels", default="", help="Comma-separated pT bin labels to stitch, e.g. 200to400,400to600.")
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

    out_dir = Path(args.outDir or f"plots/ZllCutStageVpt_2024/{out_label}")
    web_dir = Path(args.webDir or f"/afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCutStageVpt_2024_{out_label}")
    out_dir.mkdir(parents=True, exist_ok=True)
    for old_png in out_dir.glob("*.png"):
        old_png.unlink()
    z_files = {label: discover_files(args.skimBase, label, "z") for label in bin_labels}
    dy_files = {label: discover_files(args.skimBase, label, "dy") for label in bin_labels}
    missing = [
        f"{sample}:{label}"
        for sample, files_by_label in [("z", z_files), ("dy", dy_files)]
        for label, files in files_by_label.items()
        if not files
    ]
    if missing:
        raise RuntimeError(f"Could not find diagnostic skim files for {missing} under {args.skimBase}")

    summary = {
        "bin_labels": bin_labels,
        "output_label": out_label,
        "skim_base": args.skimBase,
        "normalization": "Each pT slice is scaled to its xsec using the raw diagnostic events in that slice; stitched process histograms are then unit-normalized for shape comparison.",
        "z_files": z_files,
        "dy_files": dy_files,
        "stages": {},
    }
    output_pngs = []
    for stage, stage_label in STAGES:
        z_count = read_stitched_stage_hist(args.skimBase, "z", bin_labels, stage, False, args.year, xsec_map)
        dy_count = read_stitched_stage_hist(args.skimBase, "dy", bin_labels, stage, False, args.year, xsec_map)
        png, count_info = draw_stage(ROOT, z_count, dy_count, stage, stage_label, out_label, subtitle, False, out_dir)
        output_pngs.append(str(png))
        summary["stages"][stage] = {
            "label": stage_label,
            "event_count": {
                "z_n_pass": z_count["n_pass"],
                "dy_n_pass": dy_count["n_pass"],
                **count_info,
            },
            "event_count_components": {
                "z": z_count["components"],
                "dy": dy_count["components"],
            },
            "failed_z_files": sorted(set(z_count["failed"])),
            "failed_dy_files": sorted(set(dy_count["failed"])),
        }
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "summary.json", "w") as fp:
        json.dump(summary, fp, indent=2, sort_keys=True)
        fp.write("\n")
    if args.publish:
        publish(out_dir, web_dir, args.whiphtml)
        print(f"[DONE] Published {len(output_pngs)} png(s) to {web_dir}")
    print(f"[DONE] Wrote {len(output_pngs)} png(s) to {out_dir}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
No-cut raw NanoAOD comparison of the LHE V-boson pT spectrum.

This is intentionally small and defensive: each remote file is read in a short
worker process, so one unavailable XRootD file cannot freeze the full check.
"""

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from array import array
from pathlib import Path


Z_DATASET = "/Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
DY_DATASET = "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"

Z_FILELIST = "skims/filelists/Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8_RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2_NANOAODSIM__sr0l/job_00000.txt"
DY_FILELIST = "skims/filelists/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8_RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2_NANOAODSIM__cr2l_mumu/job_00000.txt"

REDIRECTORS = [
    "root://pubxrootd.hep.wisc.edu:1094//",
    "roots://cmsxrootd.fnal.gov//",
    "roots://cms-xrd-global.cern.ch//",
    "roots://xrootd-cms.infn.it//",
    "root://xrootd-redir2-vanderbilt.sites.opensciencegrid.org:1094//",
    "root://k8s-redir.ultralight.org:1094//",
    "root://xrootd-redir1-vanderbilt.sites.opensciencegrid.org:1094//",
]

EDGES = [0, 100, 150, 180, 200, 220, 240, 260, 280, 300, 325, 350, 375, 400, 450, 500, 600, 800]


def read_lines(path, max_files):
    with open(path) as fp:
        lines = [line.strip() for line in fp if line.strip()]
    return lines[:max_files]


def store_path(url):
    if "/store/" not in url:
        return url
    return "/store/" + url.split("/store/", 1)[1]


def candidates(url):
    path = store_path(url).lstrip("/")
    out = []
    if url.startswith("root://") and "cmsxrootd.fnal.gov" not in url and "cms-xrd-global.cern.ch" not in url:
        out.append(url)
    for redirector in REDIRECTORS:
        candidate = redirector + path
        if candidate not in out:
            out.append(candidate)
    if url.startswith("roots://") and url not in out:
        out.append(url)
    return out


def worker(args):
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)

    edges = [float(x) for x in args.edges.split(",")]
    bins = array("d", edges)
    root_file = ROOT.TFile.Open(args.url)
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"could not open {args.url}")
    tree = root_file.Get("Events")
    if not tree:
        raise RuntimeError(f"missing Events tree in {args.url}")
    branches = {branch.GetName() for branch in tree.GetListOfBranches()}

    ROOT.gROOT.cd()
    h_count = ROOT.TH1D("h_count", "", len(edges) - 1, bins)
    h_signed = ROOT.TH1D("h_signed", "", len(edges) - 1, bins)
    h_count.Sumw2()
    h_signed.Sumw2()

    method = args.branch
    filled = 0
    if args.branch in branches:
        ROOT.gROOT.cd()
        draw_count = tree.Draw(f"{args.branch}>>h_count", "", "goff")
        if "genWeight" in branches:
            draw_signed = tree.Draw(f"{args.branch}>>h_signed", "((genWeight>=0)-(genWeight<0))", "goff")
        else:
            draw_signed = tree.Draw(f"{args.branch}>>h_signed", "", "goff")
        filled = max(int(draw_count), int(draw_signed))

    if h_count.Integral(0, h_count.GetNbinsX() + 1) <= 0 and {"GenPart_pt", "GenPart_pdgId"}.issubset(branches):
        h_count.Reset("ICESM")
        h_signed.Reset("ICESM")
        method = "GenPart_Z_pt"
        filled = 0
        for event in tree:
            best_pt = -1.0
            for idx in range(int(event.nGenPart)):
                if abs(int(event.GenPart_pdgId[idx])) == 23:
                    best_pt = max(best_pt, float(event.GenPart_pt[idx]))
            if best_pt < 0.0:
                continue
            signed_weight = 1.0
            if "genWeight" in branches:
                gen_weight = float(event.genWeight)
                signed_weight = 1.0 if gen_weight >= 0.0 else -1.0
            h_count.Fill(best_pt)
            h_signed.Fill(best_pt, signed_weight)
            filled += 1

    raw_integral = float(h_count.Integral(0, h_count.GetNbinsX() + 1))
    if raw_integral <= 0:
        raise RuntimeError(f"{args.branch} and GenPart_Z_pt both gave zero integral in {args.url}")

    h_count.SetDirectory(0)
    h_signed.SetDirectory(0)
    out = ROOT.TFile(args.worker_output, "RECREATE")
    h_count.Write()
    h_signed.Write()
    out.Close()
    print(json.dumps({
        "entries": int(tree.GetEntries()),
        "filled": int(filled),
        "method": method,
        "raw_integral": raw_integral,
        "signed_integral": float(h_signed.Integral(0, h_signed.GetNbinsX() + 1)),
        "url": args.url,
    }))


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


def empty_hist(ROOT, name):
    hist = ROOT.TH1D(name, "", len(EDGES) - 1, array("d", [float(x) for x in EDGES]))
    hist.Sumw2()
    hist.SetDirectory(0)
    return hist


def run_one_file(sample, url, branch, timeout, tmpdir, edges_arg):
    for candidate in candidates(url):
        out_path = tmpdir / f"{sample}_{abs(hash(candidate))}.root"
        print(f"[TRY] {sample}: {candidate}", flush=True)
        cmd = [
            sys.executable,
            "-u",
            __file__,
            "--worker",
            "--url",
            candidate,
            "--branch",
            branch,
            "--edges",
            edges_arg,
            "--worker-output",
            str(out_path),
        ]
        try:
            result = subprocess.run(cmd, text=True, capture_output=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            print(f"[WARN] {sample}: timeout after {timeout}s for {candidate}", flush=True)
            continue
        if result.returncode != 0:
            message = (result.stderr or result.stdout).strip().splitlines()
            tail = message[-1] if message else "worker failed"
            print(f"[WARN] {sample}: {tail} :: {candidate}", flush=True)
            continue
        try:
            payload = json.loads(result.stdout.strip().splitlines()[-1])
        except Exception:
            payload = {}
        print(
            f"[OK] {sample}: {candidate} "
            f"method={payload.get('method', branch)} "
            f"raw={payload.get('raw_integral', '?')} "
            f"signed={payload.get('signed_integral', '?')}",
            flush=True,
        )
        return out_path, candidate, payload
    return None, None, None


def add_worker_histograms(ROOT, target_count, target_signed, worker_output):
    root_file = ROOT.TFile.Open(str(worker_output))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"could not open worker output {worker_output}")
    h_count = root_file.Get("h_count")
    h_signed = root_file.Get("h_signed")
    if not h_count or not h_signed:
        raise RuntimeError(f"missing worker histograms in {worker_output}")
    h_count.SetDirectory(0)
    h_signed.SetDirectory(0)
    fold_flow(h_count)
    fold_flow(h_signed)
    target_count.Add(h_count)
    target_signed.Add(h_signed)
    root_file.Close()


def normalize(hist):
    total = hist.Integral(1, hist.GetNbinsX())
    if total:
        hist.Scale(1.0 / total)


def ratio_hist(ROOT, num, den, name):
    out = num.Clone(name)
    out.Reset("ICESM")
    out.SetDirectory(0)
    for ibin in range(1, out.GetNbinsX() + 1):
        n = num.GetBinContent(ibin)
        d = den.GetBinContent(ibin)
        if d == 0:
            continue
        out.SetBinContent(ibin, n / d)
        rel2 = 0.0
        if n > 0:
            rel2 += (num.GetBinError(ibin) / n) ** 2
        if d > 0:
            rel2 += (den.GetBinError(ibin) / d) ** 2
        out.SetBinError(ibin, n / d * math.sqrt(rel2) if rel2 else 0.0)
    return out


def draw(ROOT, z_hist, dy_hist, name, output_dir, subtitle):
    z = z_hist.Clone(f"{name}_z")
    dy = dy_hist.Clone(f"{name}_dy")
    z.SetDirectory(0)
    dy.SetDirectory(0)
    normalize(z)
    normalize(dy)

    z.SetLineColor(ROOT.kAzure + 2)
    z.SetMarkerColor(ROOT.kAzure + 2)
    z.SetMarkerStyle(20)
    z.SetMarkerSize(1.4)
    z.SetLineWidth(3)
    dy.SetLineColor(ROOT.kOrange + 7)
    dy.SetMarkerColor(ROOT.kOrange + 7)
    dy.SetMarkerStyle(24)
    dy.SetMarkerSize(1.4)
    dy.SetLineWidth(3)

    canvas = ROOT.TCanvas(f"c_{name}", "", 900, 900)
    top = ROOT.TPad(f"top_{name}", "", 0.0, 0.32, 1.0, 1.0)
    bot = ROOT.TPad(f"bot_{name}", "", 0.0, 0.00, 1.0, 0.32)
    top.SetMargin(0.16, 0.05, 0.03, 0.08)
    bot.SetMargin(0.16, 0.05, 0.38, 0.05)
    top.SetTicks(1, 1)
    bot.SetTicks(1, 1)
    top.Draw()
    bot.Draw()

    top.cd()
    ymax = max(z.GetMaximum(), dy.GetMaximum()) * 1.45
    z.SetMinimum(0.0)
    z.SetMaximum(ymax if ymax > 0 else 1.0)
    z.GetXaxis().SetLabelSize(0)
    z.GetYaxis().SetTitle("Unit-normalized events")
    z.GetYaxis().SetTitleSize(0.06)
    z.GetYaxis().SetTitleOffset(1.15)
    z.GetYaxis().SetLabelSize(0.052)
    z.Draw("E1 X0")
    dy.Draw("E1 X0 SAME")

    legend = ROOT.TLegend(0.50, 0.68, 0.93, 0.86)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.045)
    legend.AddEntry(z, "Z #rightarrow #nu#nu, raw Nano", "lep")
    legend.AddEntry(dy, "DY #rightarrow ll, raw Nano", "lep")
    legend.Draw()

    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(62)
    latex.SetTextSize(0.060)
    latex.DrawLatex(0.16, 0.925, "CMS")
    latex.SetTextFont(52)
    latex.SetTextSize(0.050)
    latex.DrawLatex(0.28, 0.925, "Simulation")
    latex.SetTextFont(42)
    latex.SetTextSize(0.038)
    latex.DrawLatex(0.16, 0.875, subtitle)

    bot.cd()
    ratio = ratio_hist(ROOT, dy, z, f"ratio_{name}")
    ratio.SetLineColor(ROOT.kBlack)
    ratio.SetMarkerColor(ROOT.kBlack)
    ratio.SetMarkerStyle(20)
    ratio.SetMarkerSize(1.2)
    ratio.SetMinimum(0.4)
    ratio.SetMaximum(1.6)
    ratio.GetYaxis().SetTitle("DY / Z#nu#nu")
    ratio.GetYaxis().SetTitleSize(0.075)
    ratio.GetYaxis().SetTitleOffset(0.72)
    ratio.GetYaxis().SetLabelSize(0.060)
    ratio.GetYaxis().SetNdivisions(505)
    ratio.GetXaxis().SetTitle("raw Nano V p_{T} [GeV]")
    ratio.GetXaxis().SetTitleSize(0.085)
    ratio.GetXaxis().SetLabelSize(0.070)
    ratio.Draw("E1 X0")
    line = ROOT.TLine(ratio.GetXaxis().GetXmin(), 1.0, ratio.GetXaxis().GetXmax(), 1.0)
    line.SetLineStyle(2)
    line.Draw("SAME")

    output_dir.mkdir(parents=True, exist_ok=True)
    canvas.SaveAs(str(output_dir / f"{name}.png"))


def publish(output_dir, web_dir, whiphtml, pngs):
    web_dir.mkdir(parents=True, exist_ok=True)
    index = web_dir / "index.html"
    if index.exists():
        index.unlink()
    for png in pngs:
        shutil.copy2(png, web_dir / png.name)
    if whiphtml:
        subprocess.run([sys.executable, whiphtml, str(web_dir / "*.png")], check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--maxFiles", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument("--branch", default="LHE_Vpt")
    parser.add_argument("--zFilelist", default=Z_FILELIST)
    parser.add_argument("--dyFilelist", default=DY_FILELIST)
    parser.add_argument("--outDir", default="plots/ZllSingleBinDebug_2024")
    parser.add_argument("--webDir", default="/afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllSingleBinDebug_2024")
    parser.add_argument("--whiphtml", default="/data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py")
    parser.add_argument("--noPublish", action="store_true")
    parser.add_argument("--worker", action="store_true")
    parser.add_argument("--url")
    parser.add_argument("--edges")
    parser.add_argument("--worker-output")
    args = parser.parse_args()

    if args.worker:
        worker(args)
        return

    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetErrorX(0)

    output_dir = Path(args.outDir)
    tmp_root = Path(tempfile.mkdtemp(prefix="raw_nano_zpt_", dir="/tmp"))
    edges_arg = ",".join(str(x) for x in EDGES)
    summary = {
        "z_dataset": Z_DATASET,
        "dy_dataset": DY_DATASET,
        "branch": args.branch,
        "max_files_requested": args.maxFiles,
        "samples": {},
    }

    hists = {
        "z_count": empty_hist(ROOT, "z_count"),
        "z_signed": empty_hist(ROOT, "z_signed"),
        "dy_count": empty_hist(ROOT, "dy_count"),
        "dy_signed": empty_hist(ROOT, "dy_signed"),
    }

    try:
        for sample, filelist in (("z", args.zFilelist), ("dy", args.dyFilelist)):
            urls = read_lines(filelist, args.maxFiles)
            used = []
            used_payloads = []
            failed = []
            print(f"[INFO] {sample}: trying {len(urls)} raw Nano file(s) with no event cuts", flush=True)
            for index, url in enumerate(urls, 1):
                print(f"[INFO] {sample}: file {index}/{len(urls)}", flush=True)
                worker_output, resolved, payload = run_one_file(sample, url, args.branch, args.timeout, tmp_root, edges_arg)
                if not worker_output:
                    failed.append(url)
                    continue
                add_worker_histograms(ROOT, hists[f"{sample}_count"], hists[f"{sample}_signed"], worker_output)
                used.append(resolved)
                used_payloads.append(payload or {})
            summary["samples"][sample] = {
                "filelist": filelist,
                "used_files": used,
                "used_payloads": used_payloads,
                "failed_files": failed,
                "raw_integral": float(hists[f"{sample}_count"].Integral(1, hists[f"{sample}_count"].GetNbinsX())),
                "signed_integral": float(hists[f"{sample}_signed"].Integral(1, hists[f"{sample}_signed"].GetNbinsX())),
            }
            print(f"[INFO] {sample}: used {len(used)} file(s), failed {len(failed)}", flush=True)

        if not summary["samples"]["z"]["used_files"] or not summary["samples"]["dy"]["used_files"]:
            raise RuntimeError("Need at least one readable raw Nano file from both samples")
        if summary["samples"]["z"]["raw_integral"] <= 0 or summary["samples"]["dy"]["raw_integral"] <= 0:
            raise RuntimeError("Need nonzero raw Nano histograms from both samples")

        subtitle = f"No cuts, V p_{{T}} 200-400 bin, {len(summary['samples']['z']['used_files'])} Z file(s), {len(summary['samples']['dy']['used_files'])} DY file(s)"
        output_names = [
            "Vpt_200to400_rawNano_noCuts_eventCount",
            "Vpt_200to400_rawNano_noCuts_signedGenWeight",
        ]
        for stale in output_dir.glob("*rawNano_noCuts*.png"):
            stale.unlink()
        draw(ROOT, hists["z_count"], hists["dy_count"], output_names[0], output_dir, subtitle)
        draw(ROOT, hists["z_signed"], hists["dy_signed"], output_names[1], output_dir, subtitle)
        output_pngs = [output_dir / f"{name}.png" for name in output_names]

        output_dir.mkdir(parents=True, exist_ok=True)
        with open(output_dir / "raw_nano_no_cuts_summary.json", "w") as fp:
            json.dump(summary, fp, indent=2, sort_keys=True)
            fp.write("\n")

        if not args.noPublish:
            publish(output_dir, Path(args.webDir), args.whiphtml, output_pngs)
        print(f"[DONE] Wrote raw Nano no-cut pT(Z) plots to {output_dir}", flush=True)
        if not args.noPublish:
            print(f"[DONE] Published to {args.webDir}", flush=True)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)


if __name__ == "__main__":
    main()

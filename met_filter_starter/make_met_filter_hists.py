#!/usr/bin/env python3

import argparse
import glob
import json
import math
import os
import re
from pathlib import Path

import ROOT


# Main input/output configuration.
INPUT_FILELIST = "/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/Samples/3p125pct2024/eos_filelist.txt"
INPUT_GLOB = "/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/Samples/3p125pct2024/*.root"
LUMI_JSON = "/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/Samples/3p125pct2024/Cert_Collisions2024_378981_386951_Golden.json"
OUTPUT_ROOT = "met_filter_hists.root"
OUTPUT_JSON = "met_filter_hists.metadata.json"
MAX_FILES = 0

# Analysis baseline choices.
HARDMET_MIN = 250.0
HT_MIN = 100.0
JET_PT_MIN = 30.0
JET_ETA_MAX = 2.5
LEPTON_PT_MIN = 20.0

# Rarest-first priority list for assigning events with multiple failed filters.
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

# Run 3 MET and METNoMu trigger family used in the current skims.
TRIGGER_EXACT = [
    "HLT_PFMET120_PFMHT120_IDTight",
    "HLT_PFMET120_PFMHT120_IDTight_PFHT60",
    "HLT_PFMET130_PFMHT130_IDTight",
    "HLT_PFMET140_PFMHT140_IDTight",
    "HLT_PFMETNoMu110_PFMHTNoMu110_IDTight_FilterHF",
    "HLT_PFMETNoMu120_PFMHTNoMu120_IDTight",
    "HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_FilterHF",
    "HLT_PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60",
    "HLT_PFMETNoMu130_PFMHTNoMu130_IDTight",
    "HLT_PFMETNoMu130_PFMHTNoMu130_IDTight_FilterHF",
    "HLT_PFMETNoMu140_PFMHTNoMu140_IDTight",
    "HLT_PFMETNoMu140_PFMHTNoMu140_IDTight_FilterHF",
]
TRIGGER_REGEX = [
    r"HLT_PFMET\d+_PFMHT\d+.*",
    r"HLT_PFMETNoMu\d+_PFMHTNoMu\d+.*",
]

# Histogram definitions used by the plotting script.
VARIABLES = [
    ("hardMET_pt", "hard E_{T}^{miss} [GeV]", 48, 0.0, 1200.0),
    ("TradMET_pt", "TradMET [GeV]", 48, 0.0, 1200.0),
    ("HT", "H_{T} [GeV]", 48, 100.0, 2200.0),
    ("HT5", "H_{T}(|#eta|<5) [GeV]", 48, 100.0, 2600.0),
    ("nJetSelected", "N_{jets}", 12, 0.0, 12.0),
    ("HT_over_hardMET", "H_{T} / hard E_{T}^{miss}", 48, 0.0, 8.0),
    ("HT5_over_HT", "H_{T}(|#eta|<5) / H_{T}", 48, 0.8, 3.2),
    ("MinMT_hardMET", "MinMT(j, hard E_{T}^{miss}) [GeV]", 48, 0.0, 1000.0),
    ("MinMT_TradMET", "MinMT(j, TradMET) [GeV]", 48, 0.0, 1000.0),
    ("hardMET_minus_TradMET", "hard E_{T}^{miss} - TradMET [GeV]", 48, -600.0, 600.0),
    ("Jet1_pt", "p_{T}(j_{1}) [GeV]", 48, 0.0, 1400.0),
    ("Jet1_eta", "#eta(j_{1})", 48, -5.0, 5.0),
    ("Jet1_dphi", "#Delta#phi(j_{1}, hard E_{T}^{miss})", 48, 0.0, 3.2),
    ("Jet2_pt", "p_{T}(j_{2}) [GeV]", 48, 0.0, 1000.0),
    ("Jet2_eta", "#eta(j_{2})", 48, -5.0, 5.0),
    ("Jet2_dphi", "#Delta#phi(j_{2}, hard E_{T}^{miss})", 48, 0.0, 3.2),
    ("Jet3_pt", "p_{T}(j_{3}) [GeV]", 48, 0.0, 800.0),
    ("Jet3_eta", "#eta(j_{3})", 48, -5.0, 5.0),
    ("Jet3_dphi", "#Delta#phi(j_{3}, hard E_{T}^{miss})", 48, 0.0, 3.2),
    ("Jet4_pt", "p_{T}(j_{4}) [GeV]", 48, 0.0, 600.0),
    ("Jet4_eta", "#eta(j_{4})", 48, -5.0, 5.0),
    ("Jet4_dphi", "#Delta#phi(j_{4}, hard E_{T}^{miss})", 48, 0.0, 3.2),
]


def parse_args():
    # Keep normal use simple, but allow Condor jobs to choose one file and output.
    parser = argparse.ArgumentParser(description="Make MET-filter histograms with a PyROOT event loop.")
    parser.add_argument("max_files_pos", nargs="?", type=int, help="Optional shorthand for --maxFiles.")
    parser.add_argument("--maxFiles", type=int, default=int(os.environ.get("MAX_FILES", str(MAX_FILES))))
    parser.add_argument("--inputFile", action="append", default=[], help="Process exactly this input ROOT file; may be repeated.")
    parser.add_argument("--inputList", default=INPUT_FILELIST, help="Text file with one ROOT file per line.")
    parser.add_argument("--inputGlob", default=INPUT_GLOB, help="Fallback glob if no input list exists.")
    parser.add_argument("--outputRoot", default=OUTPUT_ROOT)
    parser.add_argument("--outputJson", default=OUTPUT_JSON)
    parser.add_argument("--lumiJson", default=LUMI_JSON)
    return parser.parse_args()


def read_input_files(args):
    # Prefer the stable EOS file list, but allow a glob for quick local tests.
    if args.inputFile:
        files = list(args.inputFile)
    elif os.path.exists(args.inputList):
        with open(args.inputList) as handle:
            files = [line.strip() for line in handle if line.strip() and not line.lstrip().startswith("#")]
    else:
        files = sorted(glob.glob(args.inputGlob))
    max_files = args.max_files_pos if args.max_files_pos is not None else args.maxFiles
    if max_files > 0:
        files = files[:max_files]
    if not files:
        raise RuntimeError("No input ROOT files found.")
    return files


def load_lumi_json(path):
    # Load the certified luminosity mask as a run -> lumi interval map.
    if not path or not os.path.exists(path):
        return {}
    with open(path) as handle:
        return {int(run): intervals for run, intervals in json.load(handle).items()}


def pass_lumi_mask(run, lumi, mask):
    # Check whether an event belongs to a certified run/lumi interval.
    if not mask:
        return True
    for first, last in mask.get(int(run), []):
        if int(first) <= int(lumi) <= int(last):
            return True
    return False


def branch_names(tree):
    # Return all branch names in the NanoAOD Events tree.
    return {branch.GetName() for branch in tree.GetListOfBranches()}


def pick_triggers(keys):
    # Keep exact trigger names and regex-matched variants present in the file.
    triggers = [name for name in TRIGGER_EXACT if name in keys]
    for pattern in TRIGGER_REGEX:
        compiled = re.compile(pattern)
        triggers.extend(name for name in keys if compiled.fullmatch(name) or compiled.match(name))
    return sorted(set(triggers))


def delta_phi(phi1, phi2):
    # Compute an absolute angular separation wrapped into [0, pi].
    return abs(math.atan2(math.sin(phi1 - phi2), math.cos(phi1 - phi2)))


def delta_r(eta1, phi1, eta2, phi2):
    # Compute object separation in eta-phi.
    return math.hypot(eta1 - eta2, delta_phi(phi1, phi2))


def fill_with_overflow(hist, value):
    # Clamp underflow/overflow values into the visible edge bins.
    if value is None or not math.isfinite(value):
        return
    xmin = hist.GetXaxis().GetXmin()
    xmax = hist.GetXaxis().GetXmax()
    eps = 1.0e-9 * max(1.0, abs(xmax - xmin))
    hist.Fill(min(max(float(value), xmin + eps), xmax - eps))


def make_histograms(name_prefix=""):
    # Build one TH1 per category and variable.
    categories = ["pass_all"] + FILTER_PRIORITY
    hists = {}
    for category in categories:
        hists[category] = {}
        for name, title, nbins, xmin, xmax in VARIABLES:
            hist = ROOT.TH1D(f"{name_prefix}{category}__{name}", title, int(nbins), float(xmin), float(xmax))
            hist.Sumw2()
            hist.SetDirectory(0)
            hists[category][name] = hist
    return hists


def merge_histograms(target, source):
    # Add a completed file's histograms into the global histograms.
    for category in target:
        for name in target[category]:
            target[category][name].Add(source[category][name])


def empty_totals(files_total=0):
    # Create the small bookkeeping dictionary written beside the ROOT output.
    totals = {
        "files_total": files_total,
        "files_processed": 0,
        "files_failed": 0,
        "events": 0,
        "baseline": 0,
        "pass_all": 0,
        "any_fail": 0,
        "failed_files": [],
    }
    totals["assigned"] = {name: 0 for name in FILTER_PRIORITY}
    return totals


def merge_totals(target, source):
    # Add a completed file's counters into the global counters.
    for key in ["events", "baseline", "pass_all", "any_fail"]:
        target[key] += source[key]
    for name in FILTER_PRIORITY:
        target["assigned"][name] += source["assigned"][name]


def selected_muons(event):
    # Select loose veto muons used in the 0L analysis baseline.
    output = []
    for index in range(int(event.nMuon)):
        if event.Muon_pt[index] <= LEPTON_PT_MIN:
            continue
        if abs(event.Muon_eta[index]) >= 2.4:
            continue
        if not bool(event.Muon_looseId[index]):
            continue
        if int(event.Muon_pfIsoId[index]) < 1:
            continue
        output.append((event.Muon_pt[index], event.Muon_eta[index], event.Muon_phi[index]))
    return output


def selected_electrons(event):
    # Select loose veto electrons used in the 0L analysis baseline.
    output = []
    for index in range(int(event.nElectron)):
        if event.Electron_pt[index] <= LEPTON_PT_MIN:
            continue
        if abs(event.Electron_eta[index]) >= 2.5:
            continue
        if int(event.Electron_cutBased[index]) < 2:
            continue
        output.append((event.Electron_pt[index], event.Electron_eta[index], event.Electron_phi[index]))
    return output


def selected_photons(event):
    # Select tight photons only for the JetID veto overlap cleaning.
    output = []
    for index in range(int(event.nPhoton)):
        if event.Photon_pt[index] <= 15.0:
            continue
        if int(event.Photon_cutBased[index]) < 3:
            continue
        output.append((event.Photon_pt[index], event.Photon_eta[index], event.Photon_phi[index]))
    return output


def overlaps_any(jet_eta, jet_phi, objects, dr_max=0.4):
    # Check whether a jet overlaps any selected lepton or photon.
    return any(delta_r(jet_eta, jet_phi, obj_eta, obj_phi) < dr_max for _pt, obj_eta, obj_phi in objects)


def compute_event_variables(event, muons, electrons, photons):
    # Build central analysis jets, hard MET, and derived kinematic variables.
    analysis_jets = []
    analysis_jets5 = []
    jetid_veto = False
    veto_objects = muons + electrons + photons

    for index in range(int(event.nJet)):
        pt = float(event.Jet_pt[index])
        eta = float(event.Jet_eta[index])
        phi = float(event.Jet_phi[index])
        jet_id = int(event.Jet_jetId[index])

        if pt > JET_PT_MIN and abs(eta) < JET_ETA_MAX:
            if not overlaps_any(eta, phi, veto_objects) and jet_id < 2:
                jetid_veto = True
            if jet_id >= 2:
                analysis_jets.append((pt, eta, phi))

        if pt > JET_PT_MIN and abs(eta) < 5.0 and jet_id >= 2:
            analysis_jets5.append((pt, eta, phi))

    ht = sum(pt for pt, _eta, _phi in analysis_jets)
    ht5 = sum(pt for pt, _eta, _phi in analysis_jets5)
    sum_px = sum(pt * math.cos(phi) for pt, _eta, phi in analysis_jets)
    sum_py = sum(pt * math.sin(phi) for pt, _eta, phi in analysis_jets)
    hardmet_pt = math.hypot(sum_px, sum_py)
    hardmet_phi = math.atan2(-sum_py, -sum_px)
    tradmet_pt = float(event.PuppiMET_pt)
    tradmet_phi = float(event.PuppiMET_phi)

    values = {
        "hardMET_pt": hardmet_pt,
        "TradMET_pt": tradmet_pt,
        "HT": ht,
        "HT5": ht5,
        "nJetSelected": float(len(analysis_jets)),
        "HT_over_hardMET": ht / hardmet_pt if hardmet_pt > 0.0 else float("nan"),
        "HT5_over_HT": ht5 / ht if ht > 0.0 else float("nan"),
        "MinMT_hardMET": min_mt(analysis_jets, hardmet_pt, hardmet_phi),
        "MinMT_TradMET": min_mt(analysis_jets, tradmet_pt, tradmet_phi),
        "hardMET_minus_TradMET": hardmet_pt - tradmet_pt,
    }

    for index in range(4):
        tag = f"Jet{index + 1}"
        if index < len(analysis_jets):
            pt, eta, phi = analysis_jets[index]
            values[f"{tag}_pt"] = pt
            values[f"{tag}_eta"] = eta
            values[f"{tag}_dphi"] = delta_phi(phi, hardmet_phi)
        else:
            values[f"{tag}_pt"] = float("nan")
            values[f"{tag}_eta"] = float("nan")
            values[f"{tag}_dphi"] = float("nan")

    return jetid_veto, values


def min_mt(jets, met_pt, met_phi):
    # Compute the smallest transverse mass between selected jets and a MET axis.
    if not jets or met_pt <= 0.0:
        return float("nan")
    values = []
    for pt, _eta, phi in jets:
        values.append(math.sqrt(max(0.0, 2.0 * pt * met_pt * (1.0 - math.cos(phi - met_phi)))))
    return min(values)


def pass_trigger(event, trigger_names):
    # Apply the OR of all available analysis triggers.
    return any(bool(getattr(event, name)) for name in trigger_names)


def filter_failures(event, keys):
    # Return the MET filters that are present and false in this event.
    failed = []
    for name in FILTER_PRIORITY:
        if name in keys and not bool(getattr(event, name)):
            failed.append(name)
    return failed


def baseline_selection(event, trigger_names, lumi_json, keys):
    # Apply the current 0L hard-MET baseline and return event values.
    if not pass_lumi_mask(event.run, event.luminosityBlock, lumi_json):
        return False, None
    if not pass_trigger(event, trigger_names):
        return False, None

    muons = selected_muons(event)
    electrons = selected_electrons(event)
    photons = selected_photons(event)
    if len(muons) + len(electrons) != 0:
        return False, None

    jetid_veto, values = compute_event_variables(event, muons, electrons, photons)
    if jetid_veto:
        return False, None
    if values["hardMET_pt"] < HARDMET_MIN:
        return False, None
    if values["HT"] < HT_MIN:
        return False, None
    return True, values


def open_events_tree(path):
    # Open one ROOT file and reject broken/recovered files before event looping.
    root_file = ROOT.TFile.Open(path)
    if not root_file or root_file.IsZombie():
        raise RuntimeError("TFile.Open failed or returned a zombie file")
    if root_file.TestBit(ROOT.TFile.kRecovered):
        root_file.Close()
        raise RuntimeError("ROOT recovered this file, likely after truncation")
    tree = root_file.Get("Events")
    if not tree:
        root_file.Close()
        raise RuntimeError("missing Events tree")
    return root_file, tree


def preflight_tree(tree):
    # Read edge entries once so truncated files fail before filling histograms.
    nentries = int(tree.GetEntries())
    if nentries <= 0:
        return nentries
    if tree.GetEntry(0) <= 0:
        raise RuntimeError("could not read first Events entry")
    if nentries > 1 and tree.GetEntry(nentries - 1) <= 0:
        raise RuntimeError("could not read last Events entry")
    return nentries


def fill_selected_event(event, keys, trigger_names, lumi_json, hists, totals):
    # Apply the baseline, choose the filter category, and fill all variables.
    passed, values = baseline_selection(event, trigger_names, lumi_json, keys)
    if not passed:
        return
    totals["baseline"] += 1

    failed = filter_failures(event, keys)
    if failed:
        totals["any_fail"] += 1
        category = next(name for name in FILTER_PRIORITY if name in failed)
        totals["assigned"][category] += 1
    else:
        category = "pass_all"
        totals["pass_all"] += 1

    for var_name, value in values.items():
        fill_with_overflow(hists[category][var_name], value)


def main():
    # Set up ROOT, inputs, lumi mask, and histograms.
    args = parse_args()
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.SetDefaultSumw2(True)
    print("[INFO] Loading the 3.125% input file list and golden JSON.", flush=True)
    files = read_input_files(args)
    hists = make_histograms()
    lumi_json = load_lumi_json(args.lumiJson)
    totals = empty_totals(files_total=len(files))
    print(f"[INFO] Starting a file-by-file PyROOT loop over {len(files)} file(s).", flush=True)

    # Process each file independently so a bad copy can be skipped safely.
    for ifile, path in enumerate(files, start=1):
        root_file = None
        try:
            root_file, tree = open_events_tree(path)
            keys = branch_names(tree)
            trigger_names = pick_triggers(keys)
            if not trigger_names:
                raise RuntimeError("no analysis trigger branches found")
            nentries = preflight_tree(tree)
            print(f"[INFO] file {ifile}/{len(files)}: {path} ({nentries} events)", flush=True)
            file_hists = make_histograms(name_prefix=f"tmp_{ifile}_")
            file_totals = empty_totals(files_total=1)
            file_totals["events"] = nentries
            for iev in range(nentries):
                status = tree.GetEntry(iev)
                if status <= 0:
                    raise RuntimeError(f"GetEntry({iev}) returned {status}")
                fill_selected_event(tree, keys, trigger_names, lumi_json, file_hists, file_totals)
            merge_histograms(hists, file_hists)
            merge_totals(totals, file_totals)
            totals["files_processed"] += 1
            print(
                f"[INFO] file {ifile}/{len(files)} done: "
                f"baseline={file_totals['baseline']}, pass_all={file_totals['pass_all']}, any_fail={file_totals['any_fail']}",
                flush=True,
            )
        except Exception as exc:
            totals["files_failed"] += 1
            totals["failed_files"].append({"path": path, "reason": str(exc)})
            print(f"[WARN] skipping file {ifile}/{len(files)}: {path}", flush=True)
            print(f"[WARN]   reason: {exc}", flush=True)
        finally:
            if root_file:
                root_file.Close()

    # Persist histograms and lightweight bookkeeping.
    print("[INFO] Writing histograms and metadata.", flush=True)
    output = ROOT.TFile(args.outputRoot, "RECREATE")
    for category in hists:
        for hist in hists[category].values():
            hist.Write()
    output.Close()

    with open(args.outputJson, "w") as handle:
        json.dump(totals, handle, indent=2, sort_keys=True)
        handle.write("\n")

    print(f"[DONE] Wrote {args.outputRoot}")
    print(f"[DONE] Wrote {args.outputJson}")
    print(
        "[SUMMARY] files processed/failed/total = "
        f"{totals['files_processed']}/{totals['files_failed']}/{totals['files_total']}; "
        f"baseline={totals['baseline']}, pass_all={totals['pass_all']}, any_fail={totals['any_fail']}",
        flush=True,
    )


if __name__ == "__main__":
    main()

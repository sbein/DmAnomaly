#!/usr/bin/env python3
import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path


def sanitize_xrootd_auth_env():
    """
    Condor inherits the submit shell by default.  A stale or unreadable proxy can
    make public CMS XRootD reads fail before the client falls back cleanly.
    Keep valid credentials, but drop broken pointers loudly.
    """
    path_vars = ["X509_USER_PROXY", "BEARER_TOKEN_FILE"]
    for name in path_vars:
        value = os.environ.get(name)
        if value and not os.access(value, os.R_OK):
            print(f"[WARN] Unsetting unreadable {name}={value!r} before XRootD access.")
            os.environ.pop(name, None)

    user = os.environ.get("USER", "")
    candidates = []
    home = os.environ.get("HOME")
    if home:
        candidates.append(Path(home) / "k5-ca-proxy.pem")
    if user:
        candidates.append(Path(f"/afs/desy.de/user/{user[0]}/{user}/k5-ca-proxy.pem"))
    candidates.append(Path(f"/tmp/x509up_u{os.getuid()}"))

    if not os.environ.get("X509_USER_PROXY"):
        for candidate in candidates:
            if os.access(candidate, os.R_OK):
                os.environ["X509_USER_PROXY"] = str(candidate)
                print(f"[INFO] Using X509_USER_PROXY={candidate}")
                break


sanitize_xrootd_auth_env()

import awkward as ak
import numpy as np
import uproot
from utils import *
from analysis_config import all_trigger_families, get_region, load_regions

"""
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh

"""

#a few hard coded parameters
SCHEMA_VERSION = 12
met_or_mht_pt_cut = 250  # for skimming - baseline selection for analysis
ht_cut = 100
jetpt_min = 30.0
jeteta_max = 2.5
LEP_FRAC_MIN = 0.75

#arg parsing
ap = argparse.ArgumentParser()
ap.add_argument("--dryRun", action="store_true", help="Use private dry-run samples (FullSim/FastSim swap logic external to this job).")
ap.add_argument("--isData", action="store_true", help="Treat input as data (no gen branches, no tCounter).")
ap.add_argument("--xsec", type=float, default=0.0, help="MC cross section in pb (ignored for data).")
ap.add_argument("--axis", choices=["MHT","MET"], default=None, help="Axis used for dphi and ptmiss-like cut.")
ap.add_argument("--doDYClean", action="store_true", help="Apply DY proxy cleaning.")
ap.add_argument("--dyLepton", choices=["mu","el"], default="mu", help="Which dilepton channel to clean.")
ap.add_argument("--dyJetDrKill", type=float, default=None, help="Override dR used to associate DY leptons to jets for proxy cleaning.")
ap.add_argument("--dyJetLeptonFractionMin", type=float, default=None, help="Override minimum lepton/jet pT fraction used to remove DY lepton-dominated jets.")
ap.add_argument("--region", default="sr0l", help="Region name from configs/regions_run3.json.")
ap.add_argument("--configDir", default="configs", help="Directory containing analysis JSON configs.")
ap.add_argument("--era", default="2024", help="Era/year label stored in metadata.")
ap.add_argument("--lumiMask", default="", help="Optional golden JSON lumi mask for data.")
#ap.add_argument("--redirector", default="root://cms-xrd-global.cern.ch/", help="XRootD redirector prefix.")
ap.add_argument("--redirector", default="root://cmsxrootd.fnal.gov/", help="XRootD redirector prefix.")    
ap.add_argument("--inputList", default="", help="Text file of input files (one per line). Preferred for condor.")
ap.add_argument("--dasDataset", default="", help="DAS dataset to query if inputList not provided.")
ap.add_argument("--outFile", required=True, help="Output ROOT file path.")
ap.add_argument("--ptMinJet", type=float, default=30.0)
ap.add_argument("--etaMaxJet", type=float, default=2.5)
ap.add_argument("--nLeadingJets", type=int, default=4)
ap.add_argument(
    "--applyTriggers",
    action=argparse.BooleanOptionalAction,
    default=True,
    help="Apply the configured trigger family during skimming.",
)
ap.add_argument("--metTrigRegex", action="append", default=[], help="Regex for MET-family triggers (repeatable).")
ap.add_argument("--eleTrigRegex", action="append", default=[], help="Regex for electron triggers (repeatable).")
ap.add_argument("--maxFiles", type=int, default=0, help="If >0, only process first maxFiles files.")
ap.add_argument(
    "--diagnosticKeepAll",
    action="store_true",
    help="Write a compact diagnostic tEvent for all raw events with cumulative cut-stage flags instead of the nominal skim.",
)

args = ap.parse_args()

xsec_pb = args.xsec

if (not args.isData) and (xsec_pb == 0.0):
    if args.dasDataset:
        year, primary = infer_year_primary_from_das(args.dasDataset)
        if year and primary:
            xsec_pb = lookup_xsec_from_samples(year, primary)
            print(f"[INFO] Auto xsec from samples.py: year={year} primary={primary} xsec_pb={xsec_pb}")
        else:
            raise RuntimeError("Could not infer year/primary from --dasDataset; provide --xsec or add inference.")
    else:
        raise RuntimeError("Auto xsec requires --dasDataset; otherwise pass --xsec explicitly.")

print('after auto xsec')


# =========================
# Trigger helpers
# =========================

def dump_hlt_names(keys, max_print=None):
    hlt = sorted([k for k in keys if k.startswith("HLT_")])
    print(f"[INFO] Found {len(hlt)} HLT_ branches in first file.")
    if max_print is None:
        for k in hlt:
            print("   ", k)
    else:
        for k in hlt[:max_print]:
            print("   ", k)
        if len(hlt) > max_print:
            print(f"   ... (and {len(hlt)-max_print} more)")


def pick_hlt_branches(tree_keys, regex_list=None, exact_names=None):
    out = [name for name in (exact_names or []) if name in tree_keys]
    regex_list = regex_list or []
    for k in tree_keys:
        if not k.startswith("HLT_"):
            continue
        for rgx in regex_list:
            if re.match(rgx, k):
                out.append(k)
                break
    return sorted(set(out))

def require_any_trigger(arrs, trig_branches):
    if not trig_branches:
        # if none found (rare/misconfigured), fail-safe: keep none
        return np.zeros(len(arrs), dtype=bool)
    fired = None
    for b in trig_branches:
        if b not in arrs.fields:
            continue
        x = ak.to_numpy(arrs[b]).astype(bool)
        fired = x if fired is None else (fired | x)
    return fired if fired is not None else np.zeros(len(arrs), dtype=bool)


# -------------------------
# Trigger control knobs
# -------------------------
APPLY_TRIGGERS_DEFAULT = True

# For now: when doing DY cleaning in the electron channel, take ALL events.
# (Placeholder: set True later once you decide which triggers to use.)
APPLY_TRIGGERS_FOR_DY_ELECTRON = False

DIAGNOSTIC_XROOTD_REDIRECTORS = [
    "root://cmsxrootd.fnal.gov//",
    "root://cms-xrd-global.cern.ch//",
    "root://xrootd-cms.infn.it//",
    "root://eoscms.cern.ch//",
    "root://pubxrootd.hep.wisc.edu:1094//",
]

DIAGNOSTIC_DAVS_PREFIXES = [
    "davs://dcache-cms-webdav.desy.de:2880/pnfs/desy.de/cms/tier2",
    "davs://cmsdcache-kit-disk.gridka.de:2880/pnfs/gridka.de/cms/disk-only",
    "davs://cmsdcadisk.fnal.gov:2880/dcache/uscmsdisk",
    "davs://cmsxrootd.hep.wisc.edu:1094",
    "davs://k8s-redir-stageout.ultralight.org:1094",
    "davs://eos.cms.rcac.purdue.edu:9000",
]
DIAGNOSTIC_DAVIX_GET = "/cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/bin/davix-get"
DIAGNOSTIC_GRID_CA_PATH = "/cvmfs/grid.cern.ch/etc/grid-security/certificates"


def store_path_from_xrootd(path):
    text = str(path)
    idx = text.find("/store/")
    return text[idx:] if idx >= 0 else None


def xrootd_fallback_paths(path):
    text = str(path)
    candidates = [text]
    store_path = store_path_from_xrootd(text)
    if store_path:
        for redirector in DIAGNOSTIC_XROOTD_REDIRECTORS:
            candidates.append(redirector.rstrip("/") + "//" + store_path.lstrip("/"))
    out = []
    seen = set()
    for candidate in candidates:
        if candidate not in seen:
            out.append(candidate)
            seen.add(candidate)
    return out


def uproot_open_with_xrootd_fallback(path, timeout=180):
    errors = []
    for candidate in xrootd_fallback_paths(path):
        try:
            open_kwargs = {"timeout": timeout, "num_workers": 1}
            if str(candidate).startswith("root://"):
                open_kwargs["handler"] = uproot.source.xrootd.XRootDSource
            return uproot.open(candidate, **open_kwargs), candidate
        except Exception as exc:
            errors.append(f"{candidate}: {exc}")
    raise RuntimeError("All XRootD open attempts failed: " + " | ".join(errors[-4:]))


def davs_fallback_paths(path):
    store_path = store_path_from_xrootd(path)
    if not store_path:
        return []
    return [prefix.rstrip("/") + store_path for prefix in DIAGNOSTIC_DAVS_PREFIXES]


def stage_with_davix(path, timeout=900):
    if not os.access(DIAGNOSTIC_DAVIX_GET, os.X_OK):
        raise RuntimeError(f"davix-get is not executable at {DIAGNOSTIC_DAVIX_GET}")
    proxy = os.environ.get("X509_USER_PROXY", "")
    if not proxy or not os.access(proxy, os.R_OK):
        raise RuntimeError("No readable X509_USER_PROXY available for DAVS staging")
    store_path = store_path_from_xrootd(path)
    if not store_path:
        raise RuntimeError(f"Cannot derive /store path for DAVS staging from {path}")

    scratch_root = Path(os.environ.get("_CONDOR_SCRATCH_DIR") or os.environ.get("TMPDIR") or tempfile.gettempdir())
    scratch_dir = scratch_root / f"dm_diag_davs_{os.getpid()}"
    scratch_dir.mkdir(parents=True, exist_ok=True)
    local_path = scratch_dir / Path(store_path).name

    errors = []
    for candidate in davs_fallback_paths(path):
        if local_path.exists():
            local_path.unlink()
        cmd = [
            DIAGNOSTIC_DAVIX_GET,
            "--capath",
            DIAGNOSTIC_GRID_CA_PATH,
            "--cert",
            proxy,
            "--key",
            proxy,
            candidate,
            str(local_path),
        ]
        print(f"[INFO] Staging diagnostic input via DAVS: {candidate}")
        proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout)
        if proc.returncode == 0 and local_path.exists() and local_path.stat().st_size > 0:
            return local_path, candidate
        errors.append(f"{candidate}: rc={proc.returncode} stderr={proc.stderr.strip()[:500]}")
        try:
            local_path.unlink()
        except FileNotFoundError:
            pass

    shutil.rmtree(scratch_dir, ignore_errors=True)
    raise RuntimeError("All DAVS staging attempts failed: " + " | ".join(errors[-4:]))


def uproot_open_with_diagnostic_fallback(path, timeout=45):
    try_xrootd = os.environ.get("DIAGNOSTIC_TRY_XROOTD_FIRST", "0").lower() in ("1", "true", "yes")
    if try_xrootd:
        try:
            root_file, opened_path = uproot_open_with_xrootd_fallback(path, timeout=timeout)
            return root_file, opened_path, None
        except Exception as xrootd_exc:
            print(f"[WARN] XRootD streaming failed for {path}: {xrootd_exc}")
    local_path, staged_from = stage_with_davix(path)
    return uproot.open(str(local_path), num_workers=1), staged_from, local_path


def compute_mht(jet_pt, jet_phi, jet_eta, pt_min=jetpt_min, eta_max=jeteta_max):
    """
    MHT = - sum pT vectors of jets passing pt/eta.
    Returns (mht_pt, mht_phi, mht_px, mht_py).
    """
    mask = (jet_pt > pt_min) & (abs(jet_eta) < eta_max)
    pt = jet_pt[mask]
    phi = jet_phi[mask]

    px = ak.sum(pt * np.cos(phi), axis=1, mask_identity=True)
    py = ak.sum(pt * np.sin(phi), axis=1, mask_identity=True)
    px = ak.fill_none(px, 0.0)
    py = ak.fill_none(py, 0.0)

    mht_px = -px
    mht_py = -py
    mht_pt = np.sqrt(mht_px*mht_px + mht_py*mht_py)
    mht_phi = np.arctan2(mht_py, mht_px)

    return (np.asarray(mht_pt, dtype="float32"),
            np.asarray(mht_phi, dtype="float32"),
            np.asarray(mht_px, dtype="float32"),
            np.asarray(mht_py, dtype="float32"))


def compute_min_jet_mt(jet_pt, jet_phi, jet_eta, jet_id, axis_pt, axis_phi, pt_min=jetpt_min, eta_max=jeteta_max):
    """
    Minimum transverse mass between the event axis and any pre-cleaning,
    analysis-quality jet. This intentionally keeps lepton-matched jets.
    """
    mask = (jet_pt > pt_min) & (abs(jet_eta) < eta_max) & (jet_id >= 2)
    pt = jet_pt[mask]
    phi = jet_phi[mask]
    dphi = wrap_to_pi(phi - axis_phi[:, None])
    mt = np.sqrt(np.maximum(2.0 * pt * axis_pt[:, None] * (1.0 - np.cos(dphi)), 0.0))
    best = ak.min(mt, axis=1, mask_identity=True)
    return np.asarray(ak.fill_none(best, 0.0), dtype="float32")


def safe_ratio(numerator, denominator):
    numerator = np.asarray(numerator, dtype="float32")
    denominator = np.asarray(denominator, dtype="float32")
    return np.divide(
        numerator,
        denominator,
        out=np.zeros_like(numerator, dtype="float32"),
        where=denominator > 0,
    ).astype("float32")


def compute_transverse_mass(obj_pt, obj_phi, axis_pt, axis_phi):
    obj_pt = np.asarray(obj_pt, dtype="float32")
    obj_phi = np.asarray(obj_phi, dtype="float32")
    axis_pt = np.asarray(axis_pt, dtype="float32")
    axis_phi = np.asarray(axis_phi, dtype="float32")
    dphi = wrap_to_pi(obj_phi - axis_phi)
    mt2 = 2.0 * obj_pt * axis_pt * (1.0 - np.cos(dphi))
    return np.sqrt(np.maximum(mt2, 0.0)).astype("float32")


def compute_genHT(arrs, pt_min=30.0, eta_max=5.0):
    """Generator-level HT for stitching diagnostics, preferring LHE_HT when present."""
    if "LHE_HT" in arrs.fields:
        return np.asarray(ak.to_numpy(arrs["LHE_HT"]), dtype="float32")
    if "GenJet_pt" not in arrs.fields or "GenJet_eta" not in arrs.fields:
        return np.zeros(len(arrs), dtype="float32")
    gen_mask = (arrs["GenJet_pt"] > float(pt_min)) & (abs(arrs["GenJet_eta"]) < float(eta_max))
    gen_ht = ak.sum(arrs["GenJet_pt"][gen_mask], axis=1, mask_identity=True)
    return np.asarray(ak.fill_none(gen_ht, 0.0), dtype="float32")


def compute_genBosonPt(gen_pdgId, gen_pt, gen_statusFlags):
    """
    Generator W/Z pT for V+jets stitching diagnostics.
    Prefer last-copy bosons; fall back to any W/Z record when needed.
    """
    abs_pdg = abs(gen_pdgId)
    is_v = (abs_pdg == 23) | (abs_pdg == 24)
    is_last_copy = ((gen_statusFlags & (1 << 13)) != 0)
    pt_last = ak.where(is_v & is_last_copy, gen_pt, -1.0)
    best_last = ak.max(pt_last, axis=1, initial=-1.0)
    pt_any = ak.where(is_v, gen_pt, -1.0)
    best_any = ak.max(pt_any, axis=1, initial=-1.0)
    best = ak.where(best_last > 0, best_last, best_any)
    best = ak.where(best > 0, best, 0.0)
    return np.asarray(best, dtype="float32")


def compute_genZpt(gen_pdgId, gen_pt, gen_statusFlags):
    """Generator Z pT, preferring last-copy Z records."""
    is_z = abs(gen_pdgId) == 23
    is_last_copy = ((gen_statusFlags & (1 << 13)) != 0)
    pt_last = ak.where(is_z & is_last_copy, gen_pt, -1.0)
    best_last = ak.max(pt_last, axis=1, initial=-1.0)
    pt_any = ak.where(is_z, gen_pt, -1.0)
    best_any = ak.max(pt_any, axis=1, initial=-1.0)
    best = ak.where(best_last > 0, best_last, best_any)
    best = ak.where(best > 0, best, 0.0)
    return np.asarray(best, dtype="float32")


def output_schema(n_leading_jets=4, do_dy_clean=False):
    schema = {
        "run": "uint32",
        "luminosityBlock": "uint32",
        "event": "uint64",
        "nJet": "int32",
        "nJetSelected": "int32",
        "PuppiMET_pt": "float32",
        "PuppiMET_phi": "float32",
        "MHT_pt": "float32",
        "MHT_phi": "float32",
        "hardMET_pt": "float32",
        "hardMET_phi": "float32",
        "TradMET_pt": "float32",
        "TradMET_phi": "float32",
        "HT": "float32",
        "HT5": "float32",
        "HT_over_hardMET": "float32",
        "HT5_over_HT": "float32",
        "ptmiss": "float32",
        "ptmiss_phi": "float32",
        "MinMT": "float32",
        "MinMT_MET": "float32",
        "MinMT_hardMET": "float32",
        "minMtJetsNormalMET": "float32",
        "minMtJetsHardMET": "float32",
        "MinMT_rawJets_MET": "float32",
        "MinMT_rawJets_hardMET": "float32",
        "minMtRawJetsNormalMET": "float32",
        "minMtRawJetsHardMET": "float32",
        "min_mT": "float32",
        "min_mT_hardMET": "float32",
        "MT_lepton_MET": "float32",
        "MT_lepton_hardMET": "float32",
        "LeptonMT": "float32",
        "LeptonMT_hardMET": "float32",
        "hadronicRecoil_pt": "float32",
        "hadronicRecoil_phi": "float32",
        "TradRecoil_pt": "float32",
        "TradRecoil_phi": "float32",
        "recoil_pt": "float32",
        "recoil_phi": "float32",
        "hardRecoil_pt": "float32",
        "hardRecoil_phi": "float32",
        "hardMET_minus_PuppiMET": "float32",
        "hardMET_minus_TradMET": "float32",
        "genZpt": "float32",
        "genBosonPt": "float32",
        "genHT": "float32",
        "genBinVar": "float32",
        "nMuonSelected": "int32",
        "nElectronSelected": "int32",
        "nLeptonSelected": "int32",
        "nMuonVeto": "int32",
        "nElectronVeto": "int32",
        "nLeptonVeto": "int32",
        "nMuonControl": "int32",
        "nElectronControl": "int32",
        "nLeptonControl": "int32",
        "Lepton1_pt": "float32",
        "Lepton1_eta": "float32",
        "Lepton1_phi": "float32",
        "Lepton1_pdgId": "int32",
        "nPhotonSelected": "int32",
        "Photon1_pt": "float32",
        "Photon1_eta": "float32",
        "Photon1_phi": "float32",
        "passEventFilters": "bool",
        "passCleanedJetIDVeto": "bool",
        "passAnalysisTrigger": "bool",
        "passMETTrigger": "bool",
        "passMETNoMuTrigger": "bool",
        "passMuonControlTrigger": "bool",
        "passElectronControlTrigger": "bool",
    }
    if do_dy_clean:
        schema["Z_pt_reco"] = "float32"
        schema["mLL"] = "float32"
    for j in range(n_leading_jets):
        schema[f"Jet{j+1}_pt"] = "float32"
        schema[f"Jet{j+1}_eta"] = "float32"
        schema[f"Jet{j+1}_phi"] = "float32"
        schema[f"Jet{j+1}_dphi"] = "float32"
    return schema


def empty_output_arrays(n_leading_jets=4, do_dy_clean=False):
    return {name: np.zeros(0, dtype=dtype) for name, dtype in output_schema(n_leading_jets, do_dy_clean).items()}


def write_sidecars(out_file, cutflow, metadata):
    cutflow_path = out_file.with_suffix(".cutflow.csv")
    with open(cutflow_path, "w", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(["step", "events"])
        for step, count in cutflow.items():
            writer.writerow([step, int(count)])

    meta_path = out_file.with_suffix(".meta.json")
    with open(meta_path, "w") as fp:
        json.dump(metadata, fp, indent=2, sort_keys=True)
        fp.write("\n")


def required_input_branches(is_data):
    branches = {
        "run",
        "luminosityBlock",
        "event",
        "PuppiMET_pt",
        "PuppiMET_phi",
        "Jet_pt",
        "Jet_eta",
        "Jet_phi",
        "nJet",
        "Muon_pt",
        "Muon_eta",
        "Muon_phi",
        "Muon_mass",
        "Muon_charge",
        "Muon_looseId",
        "Muon_mediumId",
        "Muon_pfIsoId",
        "Electron_pt",
        "Electron_eta",
        "Electron_phi",
        "Electron_charge",
        "Electron_cutBased",
        "Photon_pt",
        "Photon_eta",
        "Photon_phi",
        "Photon_cutBased",
    }
    if not is_data:
        branches.update({"GenPart_pdgId", "GenPart_pt", "GenPart_statusFlags"})
    return branches


def load_lumi_mask(path):
    if not path:
        return None
    with open(path) as fp:
        payload = json.load(fp)
    return {int(run): [(int(lo), int(hi)) for lo, hi in ranges] for run, ranges in payload.items()}


def lumi_mask_pass(run_arr, lumi_arr, lumi_mask):
    if lumi_mask is None:
        return np.ones(len(run_arr), dtype=bool)
    run_np = np.asarray(run_arr)
    lumi_np = np.asarray(lumi_arr)
    keep = np.zeros(len(run_np), dtype=bool)
    for idx, (run, lumi) in enumerate(zip(run_np, lumi_np)):
        ranges = lumi_mask.get(int(run), [])
        keep[idx] = any(lo <= int(lumi) <= hi for lo, hi in ranges)
    return keep


def select_muons(arrs, cfg):
    mask = (arrs["Muon_pt"] > float(cfg["pt_min"])) & (abs(arrs["Muon_eta"]) < float(cfg["eta_max"]))
    if cfg.get("require_loose_id", False):
        mask = mask & arrs["Muon_looseId"]
    if cfg.get("require_medium_id", False):
        mask = mask & arrs["Muon_mediumId"]
    if cfg.get("min_pf_iso_id", 0) > 0:
        pf_iso = arrs["Muon_pfIsoId"] >= int(cfg["min_pf_iso_id"])
        switch_pt = cfg.get("mini_iso_switch_pt", None)
        if switch_pt is not None and "Muon_miniIsoId" in arrs.fields:
            mini_iso = arrs["Muon_miniIsoId"] >= int(cfg.get("min_mini_iso_id", 2))
            high_pt_iso = mini_iso
            if cfg.get("pf_iso_exempt_pt", None) is not None:
                # Mini-isolation is narrower, but not explicitly partner-muon
                # subtracted; keep a configurable high-pT exemption for boosted Z candidates.
                high_pt_iso = high_pt_iso | (arrs["Muon_pt"] > float(cfg["pf_iso_exempt_pt"]))
            iso = ak.where(arrs["Muon_pt"] > float(switch_pt), high_pt_iso, pf_iso)
        elif cfg.get("pf_iso_exempt_pt", None) is not None:
            iso = pf_iso | (arrs["Muon_pt"] > float(cfg["pf_iso_exempt_pt"]))
        else:
            iso = pf_iso
        mask = mask & iso
    return mask


def select_electrons(arrs, cfg):
    return (
        (arrs["Electron_pt"] > float(cfg["pt_min"])) &
        (abs(arrs["Electron_eta"]) < float(cfg["eta_max"])) &
        (arrs["Electron_cutBased"] >= int(cfg["min_cut_based"]))
    )


def summarize_leptons(arrs, mu_mask, el_mask):
    mu_pt = arrs["Muon_pt"][mu_mask]
    mu_eta = arrs["Muon_eta"][mu_mask]
    mu_phi = arrs["Muon_phi"][mu_mask]
    el_pt = arrs["Electron_pt"][el_mask]
    el_eta = arrs["Electron_eta"][el_mask]
    el_phi = arrs["Electron_phi"][el_mask]

    n_mu = ak.to_numpy(ak.num(mu_pt)).astype("int32")
    n_el = ak.to_numpy(ak.num(el_pt)).astype("int32")
    n_lep = n_mu + n_el

    lep_pt = ak.concatenate([mu_pt, el_pt], axis=1)
    lep_eta = ak.concatenate([mu_eta, el_eta], axis=1)
    lep_phi = ak.concatenate([mu_phi, el_phi], axis=1)
    lep_pdg = ak.concatenate([
        ak.ones_like(mu_pt, dtype=np.int32) * 13,
        ak.ones_like(el_pt, dtype=np.int32) * 11,
    ], axis=1)

    order = ak.argsort(lep_pt, axis=1, ascending=False)
    lep_pt = ak.pad_none(lep_pt[order], 1, clip=True)
    lep_eta = ak.pad_none(lep_eta[order], 1, clip=True)
    lep_phi = ak.pad_none(lep_phi[order], 1, clip=True)
    lep_pdg = ak.pad_none(lep_pdg[order], 1, clip=True)

    return {
        "nMuonSelected": n_mu,
        "nElectronSelected": n_el,
        "nLeptonSelected": n_lep.astype("int32"),
        "Lepton1_pt": np.asarray(ak.fill_none(lep_pt[:, 0], 0.0), dtype="float32"),
        "Lepton1_eta": np.asarray(ak.fill_none(lep_eta[:, 0], 0.0), dtype="float32"),
        "Lepton1_phi": np.asarray(ak.fill_none(lep_phi[:, 0], 0.0), dtype="float32"),
        "Lepton1_pdgId": np.asarray(ak.fill_none(lep_pdg[:, 0], 0), dtype="int32"),
    }


def summarize_lepton_counts(arrs, mu_mask, el_mask, suffix):
    return {
        f"nMuon{suffix}": ak.to_numpy(ak.num(arrs["Muon_pt"][mu_mask])).astype("int32"),
        f"nElectron{suffix}": ak.to_numpy(ak.num(arrs["Electron_pt"][el_mask])).astype("int32"),
        f"nLepton{suffix}": (
            ak.to_numpy(ak.num(arrs["Muon_pt"][mu_mask]))
            + ak.to_numpy(ak.num(arrs["Electron_pt"][el_mask]))
        ).astype("int32"),
    }


def select_photons(arrs, cfg):
    return (
        (arrs["Photon_pt"] > float(cfg["pt_min"]))
        & (arrs["Photon_cutBased"] >= int(cfg["min_cut_based"]))
    )


def summarize_photons(arrs, photon_mask):
    photon_pt = arrs["Photon_pt"][photon_mask]
    photon_eta = arrs["Photon_eta"][photon_mask]
    photon_phi = arrs["Photon_phi"][photon_mask]
    order = ak.argsort(photon_pt, axis=1, ascending=False)
    photon_pt = ak.pad_none(photon_pt[order], 1, clip=True)
    photon_eta = ak.pad_none(photon_eta[order], 1, clip=True)
    photon_phi = ak.pad_none(photon_phi[order], 1, clip=True)
    return {
        "nPhotonSelected": ak.to_numpy(ak.num(arrs["Photon_pt"][photon_mask])).astype("int32"),
        "Photon1_pt": np.asarray(ak.fill_none(photon_pt[:, 0], 0.0), dtype="float32"),
        "Photon1_eta": np.asarray(ak.fill_none(photon_eta[:, 0], 0.0), dtype="float32"),
        "Photon1_phi": np.asarray(ak.fill_none(photon_phi[:, 0], 0.0), dtype="float32"),
    }


def lepton_wp(bundle, name):
    working_points = bundle["leptons"]["working_points"]
    if name not in working_points:
        raise KeyError(f"Unknown lepton working point '{name}'")
    return working_points[name]


def jet_overlap_mask(jet_eta, jet_phi, obj_eta, obj_phi, dr_max=0.4):
    dr = delta_r(jet_eta[:, :, None], jet_phi[:, :, None], obj_eta[:, None, :], obj_phi[:, None, :])
    return ak.fill_none(ak.any(dr < dr_max, axis=2), False)


def combined_object_overlap_mask(jet_eta, jet_phi, mu_eta, mu_phi, el_eta, el_phi, photon_eta, photon_phi):
    mu_overlap = jet_overlap_mask(jet_eta, jet_phi, mu_eta, mu_phi)
    el_overlap = jet_overlap_mask(jet_eta, jet_phi, el_eta, el_phi)
    photon_overlap = jet_overlap_mask(jet_eta, jet_phi, photon_eta, photon_phi)
    return mu_overlap | el_overlap | photon_overlap


def compute_hadronic_recoil(met_pt, met_phi, lep_pt, lep_phi):
    lep_px = ak.sum(lep_pt * np.cos(lep_phi), axis=1, mask_identity=True)
    lep_py = ak.sum(lep_pt * np.sin(lep_phi), axis=1, mask_identity=True)
    lep_px = np.asarray(ak.fill_none(lep_px, 0.0), dtype="float32")
    lep_py = np.asarray(ak.fill_none(lep_py, 0.0), dtype="float32")
    recoil_px = met_pt * np.cos(met_phi) + lep_px
    recoil_py = met_pt * np.sin(met_phi) + lep_py
    return (
        np.sqrt(recoil_px * recoil_px + recoil_py * recoil_py).astype("float32"),
        np.arctan2(recoil_py, recoil_px).astype("float32"),
    )


def apply_region_selection(lepton_summary, region_cfg, veto_summary=None):
    keep = np.ones(len(lepton_summary["nLeptonSelected"]), dtype=bool)
    if "required_muons" in region_cfg:
        keep = keep & (lepton_summary["nMuonSelected"] == int(region_cfg["required_muons"]))
    if "required_electrons" in region_cfg:
        keep = keep & (lepton_summary["nElectronSelected"] == int(region_cfg["required_electrons"]))
    if veto_summary is not None:
        if "required_veto_muons" in region_cfg:
            keep = keep & (veto_summary["nMuonVeto"] == int(region_cfg["required_veto_muons"]))
        if "required_veto_electrons" in region_cfg:
            keep = keep & (veto_summary["nElectronVeto"] == int(region_cfg["required_veto_electrons"]))
        if "required_veto_leptons" in region_cfg:
            keep = keep & (veto_summary["nLeptonVeto"] == int(region_cfg["required_veto_leptons"]))
    return keep


def loose_os_dilepton_mass_keep(arrs, lepton, muon_cfg, electron_cfg, mass_window):
    if lepton == "mu":
        good = select_muons(arrs, muon_cfg)
        lep_pt = arrs["Muon_pt"][good]
        lep_eta = arrs["Muon_eta"][good]
        lep_phi = arrs["Muon_phi"][good]
        lep_m = arrs["Muon_mass"][good]
        lep_q = arrs["Muon_charge"][good]
    elif lepton == "el":
        good = select_electrons(arrs, electron_cfg)
        lep_pt = arrs["Electron_pt"][good]
        lep_eta = arrs["Electron_eta"][good]
        lep_phi = arrs["Electron_phi"][good]
        lep_m = ak.ones_like(lep_pt) * 0.000511
        lep_q = arrs["Electron_charge"][good]
    else:
        raise ValueError("lepton must be 'mu' or 'el'")
    _, _, _, _, _, _, _, _, has = select_best_os_pair(
        lep_pt,
        lep_eta,
        lep_phi,
        lep_m,
        lep_q,
        mass_window=mass_window,
        zpt_min=0.0,
    )
    return has


def event_filter_pass(arrs, filter_names):
    present = [name for name in filter_names if name in arrs.fields]
    missing = [name for name in filter_names if name not in arrs.fields]
    keep = np.ones(len(arrs), dtype=bool)
    for name in present:
        keep = keep & ak.to_numpy(arrs[name]).astype(bool)
    return keep, present, missing
            
# =========================
# DY cleaning (mu/e), minimal + robust
# =========================

def select_best_os_pair(lep_pt, lep_eta, lep_phi, lep_mass, lep_charge,
                        MZ=91.1876, mass_window=20.0, zpt_min=220.0):
    """
    Build all OS pairs and pick the one with smallest |mll - MZ| among passing.
    Returns numpy float32 arrays per-event (zeros where failing) + has mask (numpy bool).
    Robust for events with 0/1 lepton (no pairs) and for events with no passing pairs.
    """

    pairs = ak.combinations(ak.local_index(lep_pt), 2, axis=1, fields=["i", "j"])
    i, j = pairs["i"], pairs["j"]

    pt1, pt2   = lep_pt[i], lep_pt[j]
    eta1, eta2 = lep_eta[i], lep_eta[j]
    phi1, phi2 = lep_phi[i], lep_phi[j]
    m1, m2     = lep_mass[i], lep_mass[j]
    q1, q2     = lep_charge[i], lep_charge[j]

    os = (q1 * q2) < 0

    px1, py1, pz1, e1 = pt_eta_phi_m_to_pxpypze(pt1, eta1, phi1, m1)
    px2, py2, pz2, e2 = pt_eta_phi_m_to_pxpypze(pt2, eta2, phi2, m2)

    px = px1 + px2
    py = py1 + py2
    pz = pz1 + pz2
    e  = e1 + e2

    m2ll = ak.where(e*e - (px*px + py*py + pz*pz) > 0, e*e - (px*px + py*py + pz*pz), 0.0)
    mll  = np.sqrt(m2ll)
    zpt  = np.sqrt(px*px + py*py)

    ok = os & (abs(mll - MZ) < mass_window) & (zpt > zpt_min)

    # IMPORTANT: 'has' is per-event: at least one passing pair
    has = ak.to_numpy(ak.any(ok, axis=1))

    # Score only for ok pairs; otherwise inf
    score = ak.where(ok, abs(mll - MZ), np.inf)

    # best_score per event; if no ok pairs -> inf
    best_score = ak.min(score, axis=1)
    best_score = ak.fill_none(best_score, np.inf)  # handles events with no pairs at all

    # best-pair mask MUST include ok (otherwise inf==inf selects junk pairs)
    is_best = ok & (score == best_score[:, None])

    def pick(x):
        y = ak.firsts(x[is_best])   # option scalar per event
        y = ak.fill_none(y, 0.0)
        return ak.to_numpy(y).astype("float32")

    pt1c  = pick(pt1);  eta1c = pick(eta1);  phi1c = pick(phi1);  m1c = pick(m1)
    pt2c  = pick(pt2);  eta2c = pick(eta2);  phi2c = pick(phi2);  m2c = pick(m2)

    # Explicitly zero for events that don't have a valid pair
    for arr in (pt1c, eta1c, phi1c, m1c, pt2c, eta2c, phi2c, m2c):
        arr[~has] = 0.0

    return pt1c, eta1c, phi1c, m1c, pt2c, eta2c, phi2c, m2c, has




def clean_dy_proxy(
    arrs,
    lepton="mu",
    dr_kill=0.4,
    lep_frac_min=LEP_FRAC_MIN,
    muon_cfg=None,
    electron_cfg=None,
    Z_MASS_WINDOW=20.0,
    Z_PT_MIN=220.0,
):
    """
    - select Z->ll (mu or e)
    - update PuppiMET by adding lepton vectors
    - kill jets dominated by leptons within dr_kill
    Returns (arrs_clean, zpt_reco, mll_reco, pass_mask_applied)
    """
    MZ = 91.1876

    if lepton == "mu":
        if muon_cfg is None:
            raise RuntimeError("clean_dy_proxy requires muon_cfg for muon cleaning")
        good = select_muons(arrs, muon_cfg)
        lep_pt  = arrs["Muon_pt"][good]
        lep_eta = arrs["Muon_eta"][good]
        lep_phi = arrs["Muon_phi"][good]
        lep_m   = arrs["Muon_mass"][good]
        lep_q   = arrs["Muon_charge"][good]

    elif lepton == "el":
        if electron_cfg is None:
            raise RuntimeError("clean_dy_proxy requires electron_cfg for electron cleaning")
        me = 0.000511
        good = select_electrons(arrs, electron_cfg)

        lep_pt  = arrs["Electron_pt"][good]
        lep_eta = arrs["Electron_eta"][good]
        lep_phi = arrs["Electron_phi"][good]
        lep_m   = ak.ones_like(lep_pt) * me
        lep_q   = arrs["Electron_charge"][good]
    else:
        raise ValueError("lepton must be 'mu' or 'el'")

    # pick best OS pair
    (pt1,eta1,phi1,m1, pt2,eta2,phi2,m2, has) = select_best_os_pair(
        lep_pt, lep_eta, lep_phi, lep_m, lep_q,
        MZ=MZ, mass_window=Z_MASS_WINDOW, zpt_min=Z_PT_MIN
    )
    assert len(has) == len(arrs), f"has mask length {len(has)} != nEvents {len(arrs)}"
    if not np.any(has):
        return arrs[:0], np.zeros(0, dtype="float32"), np.zeros(0, dtype="float32"), has

    arrs = arrs[has]
    pt1,eta1,phi1,m1 = pt1[has],eta1[has],phi1[has],m1[has]
    pt2,eta2,phi2,m2 = pt2[has],eta2[has],phi2[has],m2[has]

    # Z pT (reco)
    px1, py1, pz1, e1 = pt_eta_phi_m_to_pxpypze(pt1, eta1, phi1, m1)
    px2, py2, pz2, e2 = pt_eta_phi_m_to_pxpypze(pt2, eta2, phi2, m2)
    zpx, zpy = (px1+px2), (py1+py2)
    zpt = np.sqrt(zpx*zpx + zpy*zpy).astype("float32")
    mll2 = (e1 + e2) ** 2 - ((px1 + px2) ** 2 + (py1 + py2) ** 2 + (pz1 + pz2) ** 2)
    mll = np.sqrt(np.maximum(mll2, 0.0)).astype("float32")

    # update MET: add leptons
    met_pt  = ak.to_numpy(arrs["PuppiMET_pt"]).astype("float32")
    met_phi = ak.to_numpy(arrs["PuppiMET_phi"]).astype("float32")
    met_px  = met_pt * np.cos(met_phi)
    met_py  = met_pt * np.sin(met_phi)
    met_px += pt1*np.cos(phi1) + pt2*np.cos(phi2)
    met_py += pt1*np.sin(phi1) + pt2*np.sin(phi2)
    met_pt_new  = np.sqrt(met_px*met_px + met_py*met_py).astype("float32")
    met_phi_new = np.arctan2(met_py, met_px).astype("float32")

    # kill jets dominated by leptons
    jet_pt  = arrs["Jet_pt"]
    jet_eta = arrs["Jet_eta"]
    jet_phi = arrs["Jet_phi"]
    jet_m   = arrs["Jet_mass"] if "Jet_mass" in arrs.fields else ak.zeros_like(jet_pt)

    dr1 = delta_r(jet_eta, jet_phi, eta1, phi1)
    dr2 = delta_r(jet_eta, jet_phi, eta2, phi2)

    # find closest jet indices
    idx = ak.local_index(jet_pt, axis=1)

    # closest for lep1
    ord1 = ak.argsort(dr1, axis=1)
    c1_dr  = ak.firsts(dr1[ord1])
    c1_pt  = ak.firsts(jet_pt[ord1])
    c1_idx = ak.firsts(idx[ord1])

    # closest for lep2
    ord2 = ak.argsort(dr2, axis=1)
    c2_dr  = ak.firsts(dr2[ord2])
    c2_pt  = ak.firsts(jet_pt[ord2])
    c2_idx = ak.firsts(idx[ord2])

    c1_dr = ak.to_numpy(ak.fill_none(c1_dr, np.inf))
    c2_dr = ak.to_numpy(ak.fill_none(c2_dr, np.inf))
    c1_pt = ak.to_numpy(ak.fill_none(c1_pt, np.inf))
    c2_pt = ak.to_numpy(ak.fill_none(c2_pt, np.inf))
    c1_idx = ak.to_numpy(ak.fill_none(c1_idx, -1)).astype(np.int64)
    c2_idx = ak.to_numpy(ak.fill_none(c2_idx, -1)).astype(np.int64)

    has1 = (c1_dr < dr_kill) & (c1_idx >= 0) & np.isfinite(c1_pt) & (c1_pt > 0)
    has2 = (c2_dr < dr_kill) & (c2_idx >= 0) & np.isfinite(c2_pt) & (c2_pt > 0)

    frac1 = np.zeros_like(pt1, dtype="float32")
    frac2 = np.zeros_like(pt2, dtype="float32")
    frac1[has1] = (pt1[has1] / c1_pt[has1]).astype("float32")
    frac2[has2] = (pt2[has2] / c2_pt[has2]).astype("float32")

    same = has1 & has2 & (c1_idx == c2_idx)
    frac12 = np.zeros_like(pt1, dtype="float32")
    frac12[same] = ((pt1[same] + pt2[same]) / c1_pt[same]).astype("float32")

    kill1  = has1 & (~same) & (frac1  > lep_frac_min)
    kill2  = has2 & (~same) & (frac2  > lep_frac_min)
    kill12 = same & (frac12 > lep_frac_min)

    kill_mask = (idx == c1_idx) & (kill1 | kill12)
    kill_mask = kill_mask | ((idx == c2_idx) & kill2)

    jet_pt2  = ak.where(kill_mask, 0.0, jet_pt)
    jet_eta2 = ak.where(kill_mask, 0.0, jet_eta)
    jet_phi2 = ak.where(kill_mask, 0.0, jet_phi)
    jet_m2   = ak.where(kill_mask, 0.0, jet_m)

    # store back
    arrs = ak.with_field(arrs, jet_pt2,  "Jet_pt")
    arrs = ak.with_field(arrs, jet_eta2, "Jet_eta")
    arrs = ak.with_field(arrs, jet_phi2, "Jet_phi")
    if "Jet_mass" in arrs.fields:
        arrs = ak.with_field(arrs, jet_m2, "Jet_mass")
    arrs = ak.with_field(arrs, met_pt_new,  "PuppiMET_pt")
    arrs = ak.with_field(arrs, met_phi_new, "PuppiMET_phi")

    return arrs, zpt, mll, has



# =========================
# Main skim
# =========================

DIAGNOSTIC_STAGE_NAMES = [
    "raw",
    "lumi",
    "eventFilters",
    "veryLooseMuons",
    "region",
    "dyClean",
    "cleanedJetID",
    "preselection",
    "trigger",
    "leadJet100",
    "leadJet250",
]

DIAGNOSTIC_VERY_LOOSE_MUON_CFG = {
    "pt_min": 0.0,
    "eta_max": 999.0,
    "require_loose_id": True,
    "require_medium_id": False,
    "min_pf_iso_id": 0,
}

def diagnostic_loose_dy_pair_keep(arrs, mass_window):
    mu_mask = select_muons(arrs, DIAGNOSTIC_VERY_LOOSE_MUON_CFG)
    _, _, _, _, _, _, _, _, has = select_best_os_pair(
        arrs["Muon_pt"][mu_mask],
        arrs["Muon_eta"][mu_mask],
        arrs["Muon_phi"][mu_mask],
        arrs["Muon_mass"][mu_mask],
        arrs["Muon_charge"][mu_mask],
        mass_window=mass_window,
        zpt_min=0.0,
    )
    return has


def diagnostic_stage_schema():
    schema = {
        "run": "uint32",
        "luminosityBlock": "uint32",
        "event": "uint64",
        "genWeightSign": "float32",
        "genBosonPt": "float32",
        "genZpt": "float32",
        "genHT": "float32",
        "Z_pt_reco": "float32",
        "mLL": "float32",
        "HT": "float32",
        "hardMET_pt": "float32",
        "TradMET_pt": "float32",
        "nJetSelected": "int32",
        "Jet1_pt": "float32",
        "MinDeltaPhiJetsHardMET": "float32",
    }
    for stage in DIAGNOSTIC_STAGE_NAMES:
        schema[f"passStage_{stage}"] = "bool"
    return schema


def empty_diagnostic_stage_arrays():
    return {name: np.zeros(0, dtype=dtype) for name, dtype in diagnostic_stage_schema().items()}


def skim_diagnostic_keep_all(
    files,
    out_file,
    is_data,
    xsec_pb,
    do_dy_clean=False,
    dy_lepton="mu",
    n_leading_jets=4,
    require_jet=True,
    met_trig_regex=None,
    ele_trig_regex=None,
    apply_triggers=True,
    pt_min_jet=jetpt_min,
    eta_max_jet=jeteta_max,
    region_name="sr0l",
    config_dir="configs",
    era="2024",
    lumi_mask_path="",
    dy_jet_dr_kill=None,
    dy_jet_lepton_fraction_min=None,
):
    """
    Diagnostic skim: keep one compact row per raw event and record cumulative
    analysis-stage flags. This is intentionally for small NanoAOD samples only.
    """

    out_file = Path(out_file)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    region_bundle = load_regions(config_dir)
    region_cfg = get_region(region_name, config_dir)
    baseline_cfg = region_bundle["baseline"]
    region_wp_name = region_cfg.get("selection_wp", "veto")
    veto_wp = lepton_wp(region_bundle, "veto")
    control_wp = lepton_wp(region_bundle, "control")
    region_wp = lepton_wp(region_bundle, region_wp_name)
    photon_cfg = region_bundle["photons"]
    event_filter_names = region_bundle["event_filters"]
    trigger_families = all_trigger_families(config_dir)
    lumi_mask = load_lumi_mask(lumi_mask_path)

    if met_trig_regex is not None:
        trigger_families["met"]["regex"] = met_trig_regex
    if ele_trig_regex is not None:
        trigger_families["electron_control"]["regex"] = ele_trig_regex

    if pt_min_jet == jetpt_min:
        pt_min_jet = float(baseline_cfg["pt_min_jet"])
    if eta_max_jet == jeteta_max:
        eta_max_jet = float(baseline_cfg["eta_max_jet"])
    n_leading_jets = int(n_leading_jets or baseline_cfg["n_leading_jets"])
    do_dy_clean = bool(do_dy_clean or region_cfg.get("do_dy_clean", False))
    dy_lepton = region_cfg.get("dy_lepton", dy_lepton)
    dy_jet_dr_kill_value = float(
        dy_jet_dr_kill if dy_jet_dr_kill is not None else region_cfg.get("dy_jet_dr_kill", 0.4)
    )
    dy_jet_lepton_fraction_min_value = float(
        dy_jet_lepton_fraction_min
        if dy_jet_lepton_fraction_min is not None
        else region_cfg.get("dy_jet_lepton_fraction_min", LEP_FRAC_MIN)
    )

    trigger_mode = region_cfg["trigger_family"]
    trigger_branches_seen = {name: set() for name in trigger_families}
    event_filters_seen = set()
    event_filters_missing = set()
    cutflow = {stage: 0 for stage in DIAGNOSTIC_STAGE_NAMES}
    file_stats = {
        "n_files_total": len(files),
        "n_files_processed": 0,
        "n_files_failed": 0,
        "n_files_missing_branches": 0,
        "n_files_with_jet_id": 0,
        "n_files_without_jet_id": 0,
    }
    acc = {}

    for path in files:
        staged_path = None
        try:
            root_file, opened_path, staged_path = uproot_open_with_diagnostic_fallback(path)
            if str(opened_path) != str(path):
                print(f"[INFO] Opened via diagnostic fallback: {opened_path}")
            with root_file as f:
                if "Events" not in f:
                    raise RuntimeError("missing Events tree")
                tree = f["Events"]
                keys = set(tree.keys())

                missing_required = sorted(required_input_branches(is_data) - keys)
                if missing_required:
                    file_stats["n_files_missing_branches"] += 1
                    print(f"[WARN] Skipping {path}: missing required branches {missing_required}")
                    continue

                trigger_branches = {
                    name: pick_hlt_branches(
                        keys,
                        regex_list=family_cfg.get("regex", []),
                        exact_names=family_cfg.get("exact_names", []),
                    )
                    for name, family_cfg in trigger_families.items()
                }

                branches = [
                    "run", "luminosityBlock", "event",
                    "PuppiMET_pt", "PuppiMET_phi",
                    "Jet_pt", "Jet_eta", "Jet_phi", "nJet",
                    "Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge",
                    "Muon_looseId", "Muon_mediumId", "Muon_pfIsoId",
                    "Electron_pt", "Electron_eta", "Electron_phi", "Electron_charge", "Electron_cutBased",
                    "Photon_pt", "Photon_eta", "Photon_phi", "Photon_cutBased",
                ]
                if "Jet_mass" in keys:
                    branches.append("Jet_mass")
                if "Jet_jetId" in keys:
                    branches.append("Jet_jetId")
                    file_stats["n_files_with_jet_id"] += 1
                else:
                    file_stats["n_files_without_jet_id"] += 1
                branches += [name for name in event_filter_names if name in keys]

                if not is_data:
                    branches += ["GenPart_pdgId", "GenPart_pt", "GenPart_statusFlags"]
                    for gen_branch in ["GenJet_pt", "GenJet_eta", "LHE_HT", "LHE_Vpt", "genWeight"]:
                        if gen_branch in keys:
                            branches.append(gen_branch)

                for names in trigger_branches.values():
                    branches += names
                for opt_branch in [
                    "Muon_mediumId",
                    "Muon_miniIsoId",
                    "Electron_convVeto",
                    "Electron_lostHits",
                    "Electron_tightCharge",
                    "Electron_mvaIso_WP80",
                ]:
                    if opt_branch in keys:
                        branches.append(opt_branch)

                branches = [b for b in sorted(set(branches)) if b in keys]
                arrs = tree.arrays(branches, library="ak")
                if "Jet_jetId" not in arrs.fields:
                    print(f"[WARN] {path} has no Jet_jetId branch; JetID veto unavailable for this file, assuming pass.")
                    arrs = ak.with_field(arrs, ak.ones_like(arrs["Jet_pt"], dtype=np.int32) * 2, "Jet_jetId")
        except Exception as exc:
            file_stats["n_files_failed"] += 1
            print(f"[WARN] Skipping unreadable input file {path}: {exc}")
            continue
        finally:
            if staged_path is not None:
                stage_dir = Path(staged_path).parent
                try:
                    Path(staged_path).unlink()
                except FileNotFoundError:
                    pass
                shutil.rmtree(stage_dir, ignore_errors=True)

        file_stats["n_files_processed"] += 1
        n_raw = len(arrs["event"])
        cutflow["raw"] += n_raw
        idx_raw = np.arange(n_raw, dtype=np.int64)
        flags = {
            "raw": np.ones(n_raw, dtype=bool),
            "lumi": np.zeros(n_raw, dtype=bool),
            "eventFilters": np.zeros(n_raw, dtype=bool),
            "veryLooseMuons": np.zeros(n_raw, dtype=bool),
            "region": np.zeros(n_raw, dtype=bool),
            "dyClean": np.zeros(n_raw, dtype=bool),
            "cleanedJetID": np.zeros(n_raw, dtype=bool),
            "preselection": np.zeros(n_raw, dtype=bool),
            "trigger": np.zeros(n_raw, dtype=bool),
            "leadJet100": np.zeros(n_raw, dtype=bool),
            "leadJet250": np.zeros(n_raw, dtype=bool),
        }
        trigger_pass_all = np.zeros(n_raw, dtype=bool)
        zpt_reco_all = np.zeros(n_raw, dtype="float32")
        mll_reco_all = np.zeros(n_raw, dtype="float32")
        ht_all = np.zeros(n_raw, dtype="float32")
        hardmet_all = np.zeros(n_raw, dtype="float32")
        tradmet_all = np.zeros(n_raw, dtype="float32")
        njet_selected_all = np.zeros(n_raw, dtype="int32")
        jet1_pt_all = np.zeros(n_raw, dtype="float32")
        min_dphi_jets_hardmet_all = np.zeros(n_raw, dtype="float32")

        if not is_data:
            genZpt = compute_genZpt(arrs["GenPart_pdgId"], arrs["GenPart_pt"], arrs["GenPart_statusFlags"])
            if "LHE_Vpt" in arrs.fields:
                genBosonPt = np.asarray(ak.to_numpy(arrs["LHE_Vpt"]), dtype="float32")
            else:
                genBosonPt = compute_genBosonPt(arrs["GenPart_pdgId"], arrs["GenPart_pt"], arrs["GenPart_statusFlags"])
            genHT = compute_genHT(arrs, pt_min=pt_min_jet, eta_max=5.0)
            if "genWeight" in arrs.fields:
                genWeightSign = np.where(np.asarray(ak.to_numpy(arrs["genWeight"]), dtype="float32") >= 0.0, 1.0, -1.0).astype("float32")
            else:
                genWeightSign = np.ones(n_raw, dtype="float32")
        else:
            genZpt = np.zeros(n_raw, dtype="float32")
            genBosonPt = np.zeros(n_raw, dtype="float32")
            genHT = np.zeros(n_raw, dtype="float32")
            genWeightSign = np.ones(n_raw, dtype="float32")

        if not is_data:
            acc.setdefault("__counter_one__", []).append(np.ones(n_raw, dtype="uint8"))

        idx = idx_raw
        current = arrs

        lumi_keep = lumi_mask_pass(current["run"], current["luminosityBlock"], lumi_mask) if is_data else np.ones(len(current), dtype=bool)
        flags["lumi"][idx[lumi_keep]] = True
        cutflow["lumi"] += int(np.count_nonzero(lumi_keep))
        current = current[lumi_keep]
        idx = idx[lumi_keep]
        if len(current) > 0:
            filters_pass, filters_present, filters_missing = event_filter_pass(current, event_filter_names)
            event_filters_seen.update(filters_present)
            event_filters_missing.update(filters_missing)
            flags["eventFilters"][idx[filters_pass]] = True
            cutflow["eventFilters"] += int(np.count_nonzero(filters_pass))
            current = current[filters_pass]
            idx = idx[filters_pass]

        if len(current) > 0:
            trigger_passes = {}
            for family_name, family_branches in trigger_branches.items():
                trigger_branches_seen[family_name].update(family_branches)
                trigger_passes[family_name] = require_any_trigger(current, family_branches)
            apply_trigs = APPLY_TRIGGERS_DEFAULT and apply_triggers
            if apply_trigs:
                trig_branches = sorted(trigger_branches_seen[trigger_mode])
                if len(trig_branches) == 0:
                    trigger_keep = np.zeros(len(current), dtype=bool)
                    print(f"[WARN] No trigger branches found for mode={trigger_mode}; rejecting all events in {path}.")
                else:
                    trigger_keep = trigger_passes[trigger_mode]
            else:
                trigger_keep = np.ones(len(current), dtype=bool)
            trigger_pass_all[idx[trigger_keep]] = True

        if len(current) > 0:
            apply_very_loose_muons = bool(do_dy_clean and dy_lepton == "mu")
            if apply_very_loose_muons:
                very_loose_mu_mask = select_muons(current, DIAGNOSTIC_VERY_LOOSE_MUON_CFG)
                very_loose_keep = ak.to_numpy(ak.num(current["Muon_pt"][very_loose_mu_mask]) >= 2)
            else:
                very_loose_keep = np.ones(len(current), dtype=bool)
            flags["veryLooseMuons"][idx[very_loose_keep]] = True
            cutflow["veryLooseMuons"] += int(np.count_nonzero(very_loose_keep))
            current = current[very_loose_keep]
            idx = idx[very_loose_keep]

        if len(current) > 0:
            if do_dy_clean and dy_lepton == "mu":
                region_keep = diagnostic_loose_dy_pair_keep(
                    current,
                    mass_window=region_cfg.get("z_mass_window", 20.0),
                )
            else:
                veto_mu_mask = select_muons(current, veto_wp["muon"])
                veto_el_mask = select_electrons(current, veto_wp["electron"])
                region_mu_mask = select_muons(current, region_wp["muon"])
                region_el_mask = select_electrons(current, region_wp["electron"])
                lepton_summary = summarize_leptons(current, region_mu_mask, region_el_mask)
                veto_summary = summarize_lepton_counts(current, veto_mu_mask, veto_el_mask, "Veto")
                region_keep = apply_region_selection(lepton_summary, region_cfg, veto_summary=veto_summary)
            flags["region"][idx[region_keep]] = True
            cutflow["region"] += int(np.count_nonzero(region_keep))
            current = current[region_keep]
            idx = idx[region_keep]

        if len(current) > 0:
            if do_dy_clean:
                current, zpt_reco, mll_reco, clean_keep = clean_dy_proxy(
                    current,
                    lepton=dy_lepton,
                    dr_kill=dy_jet_dr_kill_value,
                    lep_frac_min=dy_jet_lepton_fraction_min_value,
                    muon_cfg=DIAGNOSTIC_VERY_LOOSE_MUON_CFG if dy_lepton == "mu" else region_wp["muon"],
                    electron_cfg=region_wp["electron"],
                    Z_MASS_WINDOW=region_cfg.get("z_mass_window", 20.0),
                    Z_PT_MIN=0.0 if dy_lepton == "mu" else region_cfg.get("z_pt_min", 220.0),
                )
                idx_clean = idx[clean_keep]
                flags["dyClean"][idx_clean] = True
                zpt_reco_all[idx_clean] = zpt_reco
                mll_reco_all[idx_clean] = mll_reco
                cutflow["dyClean"] += len(idx_clean)
                idx = idx_clean
            else:
                flags["dyClean"][idx] = True
                cutflow["dyClean"] += len(idx)

        if len(current) > 0:
            region_mu_mask = select_muons(
                current,
                DIAGNOSTIC_VERY_LOOSE_MUON_CFG if do_dy_clean and dy_lepton == "mu" else region_wp["muon"],
            )
            region_el_mask = select_electrons(current, region_wp["electron"])
            photon_mask = select_photons(current, photon_cfg)
            quality_overlap = combined_object_overlap_mask(
                current["Jet_eta"],
                current["Jet_phi"],
                current["Muon_eta"][region_mu_mask],
                current["Muon_phi"][region_mu_mask],
                current["Electron_eta"][region_el_mask],
                current["Electron_phi"][region_el_mask],
                current["Photon_eta"][photon_mask],
                current["Photon_phi"][photon_mask],
            )
            quality_jets = (
                (current["Jet_pt"] > pt_min_jet)
                & (abs(current["Jet_eta"]) < eta_max_jet)
                & (~quality_overlap)
            )
            bad_cleaned_jets = quality_jets & (current["Jet_jetId"] < 2)
            pass_cleaned_jet_id_veto = ~ak.to_numpy(ak.any(bad_cleaned_jets, axis=1))
            flags["cleanedJetID"][idx[pass_cleaned_jet_id_veto]] = True
            cutflow["cleanedJetID"] += int(np.count_nonzero(pass_cleaned_jet_id_veto))
            current = current[pass_cleaned_jet_id_veto]
            idx = idx[pass_cleaned_jet_id_veto]

        if len(current) > 0:
            jets_pt = current["Jet_pt"]
            jets_eta = current["Jet_eta"]
            jets_phi = current["Jet_phi"]
            jets_id = current["Jet_jetId"]
            jet_mask = (jets_pt > pt_min_jet) & (abs(jets_eta) < eta_max_jet) & (jets_id >= 2)
            jets_pt_sel = jets_pt[jet_mask]
            jets_eta_sel = jets_eta[jet_mask]
            jets_phi_sel = jets_phi[jet_mask]
            order = ak.argsort(jets_pt_sel, axis=1, ascending=False)
            jets_pt_sel = jets_pt_sel[order]
            jets_eta_sel = jets_eta_sel[order]
            jets_phi_sel = jets_phi_sel[order]
            n_sel = ak.num(jets_pt_sel)
            leading_jet_pt = np.asarray(ak.fill_none(ak.firsts(jets_pt_sel), 0.0), dtype="float32")
            HT = ak.sum(jets_pt_sel, axis=1, mask_identity=True)
            HT = np.asarray(ak.fill_none(HT, 0.0), dtype="float32")
            mht_pt, mht_phi, _, _ = compute_mht(
                jets_pt_sel,
                jets_phi_sel,
                jets_eta_sel,
                pt_min=pt_min_jet,
                eta_max=eta_max_jet,
            )
            dphi_to_hardmet = abs(wrap_to_pi(jets_phi_sel - mht_phi[:, None]))
            dphi_first4 = ak.pad_none(dphi_to_hardmet, n_leading_jets, clip=True)
            min_dphi_first4 = np.asarray(
                ak.fill_none(ak.min(dphi_first4, axis=1), np.pi),
                dtype="float32",
            )
            pass_pre = (mht_pt > float(baseline_cfg["ptmiss_min"])) & (HT > float(baseline_cfg["ht_min"]))
            if require_jet:
                pass_pre = pass_pre & (ak.to_numpy(n_sel) > 0)
            idx_pre = idx[pass_pre]
            flags["preselection"][idx_pre] = True
            trigger_keep_current = trigger_pass_all[idx]
            final_trigger_keep = trigger_pass_all[idx_pre]
            idx_trigger = idx_pre[final_trigger_keep]
            flags["trigger"][idx_trigger] = True
            pass_lead100 = pass_pre & trigger_keep_current & (leading_jet_pt > 100.0)
            pass_lead250 = pass_lead100 & (leading_jet_pt > 250.0)
            flags["leadJet100"][idx[pass_lead100]] = True
            flags["leadJet250"][idx[pass_lead250]] = True
            cutflow["preselection"] += int(np.count_nonzero(pass_pre))
            cutflow["trigger"] += int(np.count_nonzero(final_trigger_keep))
            cutflow["leadJet100"] += int(np.count_nonzero(pass_lead100))
            cutflow["leadJet250"] += int(np.count_nonzero(pass_lead250))
            ht_all[idx] = HT
            hardmet_all[idx] = mht_pt
            tradmet_all[idx] = np.asarray(ak.to_numpy(current["PuppiMET_pt"]), dtype="float32")
            njet_selected_all[idx] = np.asarray(ak.to_numpy(n_sel), dtype="int32")
            jet1_pt_all[idx] = leading_jet_pt
            min_dphi_jets_hardmet_all[idx] = min_dphi_first4

        flat = {
            "run": np.asarray(arrs["run"], dtype="uint32"),
            "luminosityBlock": np.asarray(arrs["luminosityBlock"], dtype="uint32"),
            "event": np.asarray(arrs["event"], dtype="uint64"),
            "genWeightSign": genWeightSign,
            "genBosonPt": genBosonPt,
            "genZpt": genZpt,
            "genHT": genHT,
            "Z_pt_reco": zpt_reco_all,
            "mLL": mll_reco_all,
            "HT": ht_all,
            "hardMET_pt": hardmet_all,
            "TradMET_pt": tradmet_all,
            "nJetSelected": njet_selected_all,
            "Jet1_pt": jet1_pt_all,
            "MinDeltaPhiJetsHardMET": min_dphi_jets_hardmet_all,
            **{f"passStage_{stage}": values for stage, values in flags.items()},
        }
        for key, value in flat.items():
            acc.setdefault(key, []).append(value)

    if files and file_stats["n_files_processed"] == 0:
        raise RuntimeError(
            "No input files were processed successfully for diagnostic skim. "
            f"total={file_stats['n_files_total']} failed={file_stats['n_files_failed']} "
            f"missing_branches={file_stats['n_files_missing_branches']}."
        )

    with uproot.recreate(str(out_file)) as fout:
        if not is_data:
            one = np.concatenate(acc.get("__counter_one__", []), axis=0) if acc.get("__counter_one__") else np.zeros(0, dtype="uint8")
            fout["tCounter"] = {"one": one}
            acc.pop("__counter_one__", None)
        if acc:
            out = {key: np.concatenate(values, axis=0) for key, values in acc.items()}
            n_out = len(next(iter(out.values())))
            for name, dtype in diagnostic_stage_schema().items():
                out.setdefault(name, np.zeros(n_out, dtype=dtype))
            fout["tEvent"] = out
        else:
            fout["tEvent"] = empty_diagnostic_stage_arrays()
        fout["tMeta"] = {
            "isData": np.array([1 if is_data else 0], dtype="int32"),
            "xsec_pb": np.array([0.0 if is_data else float(xsec_pb)], dtype="float32"),
            "nRaw": np.array([int(cutflow["raw"])], dtype="int64"),
            "schemaVersion": np.array([SCHEMA_VERSION], dtype="int32"),
            "diagnosticKeepAll": np.array([1], dtype="int32"),
            **{f"nAfter_{stage}": np.array([int(cutflow[stage])], dtype="int64") for stage in DIAGNOSTIC_STAGE_NAMES},
            **{key: np.array([int(value)], dtype="int32") for key, value in file_stats.items()},
        }

    metadata = {
        "schema_version": SCHEMA_VERSION,
        "diagnostic_keep_all": True,
        "is_data": bool(is_data),
        "xsec_pb": 0.0 if is_data else float(xsec_pb),
        "era": era,
        "region": region_name,
        "selection_wp": region_wp_name,
        "do_dy_clean": bool(do_dy_clean),
        "dy_lepton": dy_lepton if do_dy_clean else None,
        "dy_jet_dr_kill": dy_jet_dr_kill_value if do_dy_clean else None,
        "dy_jet_lepton_fraction_min": dy_jet_lepton_fraction_min_value if do_dy_clean else None,
        "stage_names": DIAGNOSTIC_STAGE_NAMES,
        "stage_contract": "Each passStage_* branch is cumulative relative to raw NanoAOD events in the file; in this diagnostic mode trigger is evaluated after event filters. For DY muon cleaning, the region and cleaning stages use loose-ID muons with no practical pT/eta/isolation cut and require only an OS dimuon in the Z mass window. Final diagnostic stages require leading cleaned analysis jet pT > 100 and > 250 GeV. No pT(mumu) or dphi requirement is applied.",
        "very_loose_muon_stage": DIAGNOSTIC_VERY_LOOSE_MUON_CFG,
        "very_loose_muon_stage_applies_only_to_muon_dy_cleaning": bool(do_dy_clean and dy_lepton == "mu"),
        "diagnostic_dy_region_policy": "For muon DY-cleaning diagnostics only: require at least one opposite-sign loose-ID dimuon pair in the Z mass window; no pT, eta, isolation, exact-muon-count, or reco-Z-pT cut is applied before the explicit later stages.",
        "lead_jet_diagnostic_stages": {"leadJet100": 100.0, "leadJet250": 250.0},
        "diagnostic_kinematic_branches": ["HT", "hardMET_pt", "TradMET_pt", "nJetSelected", "Jet1_pt", "MinDeltaPhiJetsHardMET"],
        "baseline_axis_policy": "hardMET/MHT only",
        "trigger_mode": trigger_mode,
        "trigger_branches_seen": {name: sorted(paths) for name, paths in trigger_branches_seen.items()},
        "event_filters_seen": sorted(event_filters_seen),
        "event_filters_missing": sorted(event_filters_missing),
        "lumi_mask": lumi_mask_path or None,
        "apply_triggers": bool(apply_triggers),
        **file_stats,
        **{f"n_{stage}": int(value) for stage, value in cutflow.items()},
    }
    write_sidecars(out_file, cutflow, metadata)


def skim_files(
    files,
    out_file,
    is_data,
    xsec_pb,
    do_dy_clean=False,
    dy_lepton="mu",
    axis="MHT",
    n_leading_jets=4,
    require_jet=True,
    met_trig_regex=None,
    ele_trig_regex=None,
    apply_triggers=True,
    pt_min_jet=jetpt_min,
    eta_max_jet=jeteta_max,
    region_name="sr0l",
    config_dir="configs",
    era="2024",
    lumi_mask_path="",
    dy_jet_dr_kill=None,
    dy_jet_lepton_fraction_min=None,
):
    """
    Write:
      - tCounter: one entry per raw event (MC only; uses branch 'one'=1)
      - tEvent: skimmed events after triggers + basic preselection + optional DY cleaning
      - tMeta: xsec/isData
    """

    out_file = Path(out_file)
    print('gonna try to make the directory for', out_file.parent)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    region_bundle = load_regions(config_dir)
    region_cfg = get_region(region_name, config_dir)
    baseline_cfg = region_bundle["baseline"]
    region_wp_name = region_cfg.get("selection_wp", "veto")
    veto_wp = lepton_wp(region_bundle, "veto")
    control_wp = lepton_wp(region_bundle, "control")
    region_wp = lepton_wp(region_bundle, region_wp_name)
    photon_cfg = region_bundle["photons"]
    event_filter_names = region_bundle["event_filters"]
    trigger_families = all_trigger_families(config_dir)
    lumi_mask = load_lumi_mask(lumi_mask_path)

    if met_trig_regex is not None:
        trigger_families["met"]["regex"] = met_trig_regex
    if ele_trig_regex is not None:
        trigger_families["electron_control"]["regex"] = ele_trig_regex

    if axis is None:
        axis = baseline_cfg["axis"]
    if str(axis).upper() != "MHT":
        print(f"[WARN] Ignoring requested axis={axis}; Run-3 baseline selections now use hardMET/MHT only.")
    axis = "MHT"
    if pt_min_jet == jetpt_min:
        pt_min_jet = float(baseline_cfg["pt_min_jet"])
    if eta_max_jet == jeteta_max:
        eta_max_jet = float(baseline_cfg["eta_max_jet"])
    n_leading_jets = int(n_leading_jets or baseline_cfg["n_leading_jets"])
    do_dy_clean = bool(do_dy_clean or region_cfg.get("do_dy_clean", False))
    dy_lepton = region_cfg.get("dy_lepton", dy_lepton)
    dy_jet_dr_kill_value = float(
        dy_jet_dr_kill if dy_jet_dr_kill is not None else region_cfg.get("dy_jet_dr_kill", 0.4)
    )
    dy_jet_lepton_fraction_min_value = float(
        dy_jet_lepton_fraction_min
        if dy_jet_lepton_fraction_min is not None
        else region_cfg.get("dy_jet_lepton_fraction_min", LEP_FRAC_MIN)
    )

    # We accumulate arrays in lists to concatenate once
    acc = {}
    n_raw_total = 0
    cutflow = {
        "raw": 0,
        "after_lumi_mask": 0,
        "after_event_filters": 0,
        "after_trigger": 0,
        "after_region": 0,
        "after_dy_clean": 0,
        "after_cleaned_jet_id_veto": 0,
        "after_preselection": 0,
    }
    file_stats = {
        "n_files_total": len(files),
        "n_files_processed": 0,
        "n_files_failed": 0,
        "n_files_missing_branches": 0,
        "n_files_with_jet_id": 0,
        "n_files_without_jet_id": 0,
    }
    trigger_branches_seen = {name: set() for name in trigger_families}
    event_filters_seen = set()
    event_filters_missing = set()
    trigger_mode = region_cfg["trigger_family"]

    printed_trigs = False
    for path in files:
        staged_path = None
        try:
            if str(path).startswith("root://"):
                root_file, opened_path, staged_path = uproot_open_with_diagnostic_fallback(path)
            else:
                root_file, opened_path = uproot.open(path, num_workers=1), path
            if str(opened_path) != str(path):
                print(f"[INFO] Opened via input fallback: {opened_path}")
            with root_file as f:
                if "Events" not in f:
                    raise RuntimeError("missing Events tree")
                tree = f["Events"]
                keys = set(tree.keys())

                missing_required = sorted(required_input_branches(is_data) - keys)
                if missing_required:
                    file_stats["n_files_missing_branches"] += 1
                    print(f"[WARN] Skipping {path}: missing required branches {missing_required}")
                    continue

                # Trigger branches discovered from file
                trigger_branches = {
                    name: pick_hlt_branches(
                        keys,
                        regex_list=family_cfg.get("regex", []),
                        exact_names=family_cfg.get("exact_names", []),
                    )
                    for name, family_cfg in trigger_families.items()
                }

                if not printed_trigs:
                    print("[INFO] Trigger dump from first readable file:")
                    dump_hlt_names(keys, max_print=80)
                    printed_trigs = True

                # branches we need
                branches = [
                    "run", "luminosityBlock", "event",
                    "PuppiMET_pt", "PuppiMET_phi",
                    "Jet_pt", "Jet_eta", "Jet_phi",
                    "nJet",
                    "Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge",
                    "Muon_looseId", "Muon_mediumId", "Muon_pfIsoId",
                    "Electron_pt", "Electron_eta", "Electron_phi", "Electron_charge", "Electron_cutBased",
                    "Photon_pt", "Photon_eta", "Photon_phi", "Photon_cutBased",
                ]
                if "Jet_mass" in keys:
                    branches.append("Jet_mass")
                if "Jet_jetId" in keys:
                    branches.append("Jet_jetId")
                    file_stats["n_files_with_jet_id"] += 1
                else:
                    file_stats["n_files_without_jet_id"] += 1
                branches += [name for name in event_filter_names if name in keys]

                # gen for MC
                if not is_data:
                    branches += ["GenPart_pdgId", "GenPart_pt", "GenPart_statusFlags"]
                    for gen_branch in ["GenJet_pt", "GenJet_eta", "LHE_HT", "LHE_Vpt"]:
                        if gen_branch in keys:
                            branches.append(gen_branch)

                # triggers and optional lepton-ID extras
                for names in trigger_branches.values():
                    branches += names
                for opt_branch in [
                    "Muon_mediumId",
                    "Muon_miniIsoId",
                    "Electron_convVeto",
                    "Electron_lostHits",
                    "Electron_tightCharge",
                    "Electron_mvaIso_WP80",
                ]:
                    if opt_branch in keys:
                        branches.append(opt_branch)

                # keep only existing branches
                branches = [b for b in branches if b in keys]
                arrs = tree.arrays(branches, library="ak")
                if "Jet_jetId" not in arrs.fields:
                    print(f"[WARN] {path} has no Jet_jetId branch; JetID veto unavailable for this file, assuming pass.")
                    arrs = ak.with_field(arrs, ak.ones_like(arrs["Jet_pt"], dtype=np.int32) * 2, "Jet_jetId")
        except Exception as exc:
            file_stats["n_files_failed"] += 1
            print(f"[WARN] Skipping unreadable input file {path}: {exc}")
            continue
        finally:
            if staged_path is not None:
                stage_dir = Path(staged_path).parent
                try:
                    Path(staged_path).unlink()
                except FileNotFoundError:
                    pass
                shutil.rmtree(stage_dir, ignore_errors=True)

        file_stats["n_files_processed"] += 1

        n_raw = len(arrs["event"])
        n_raw_total += n_raw
        cutflow["raw"] += n_raw

        # MC counter: one entry per input event BEFORE cuts
        # (branchless TTrees are not robust with uproot; use `one`.)
        if not is_data:
            acc.setdefault("__counter_one__", []).append(np.ones(n_raw, dtype="uint8"))

        lumi_keep = lumi_mask_pass(arrs["run"], arrs["luminosityBlock"], lumi_mask) if is_data else np.ones(len(arrs), dtype=bool)
        arrs = arrs[lumi_keep]
        cutflow["after_lumi_mask"] += len(arrs)

        if len(arrs) == 0:
            continue

        filters_pass, filters_present, filters_missing = event_filter_pass(arrs, event_filter_names)
        event_filters_seen.update(filters_present)
        event_filters_missing.update(filters_missing)
        arrs = arrs[filters_pass]
        cutflow["after_event_filters"] += len(arrs)

        if len(arrs) == 0:
            continue

        trigger_passes = {}
        for family_name, family_branches in trigger_branches.items():
            trigger_branches_seen[family_name].update(family_branches)
            trigger_passes[family_name] = require_any_trigger(arrs, family_branches)

        # -------------------------
        # Trigger selection
        # -------------------------
        apply_trigs = APPLY_TRIGGERS_DEFAULT and apply_triggers
        if apply_trigs:
            trig_branches = sorted(trigger_branches_seen[trigger_mode])
            if len(trig_branches) == 0:
                print(f"[WARN] No trigger branches found for mode={trigger_mode}; rejecting all events in {path}.")
                arrs = arrs[:0]
            else:
                trigger_keep = trigger_passes[trigger_mode]
                arrs = arrs[trigger_keep]
                trigger_passes = {name: values[trigger_keep] for name, values in trigger_passes.items()}
        else:
            trigger_mode = "disabled"

        cutflow["after_trigger"] += len(arrs)

        if len(arrs) == 0:
            continue

        veto_mu_mask = select_muons(arrs, veto_wp["muon"])
        veto_el_mask = select_electrons(arrs, veto_wp["electron"])
        control_mu_mask = select_muons(arrs, control_wp["muon"])
        control_el_mask = select_electrons(arrs, control_wp["electron"])
        region_mu_mask = select_muons(arrs, region_wp["muon"])
        region_el_mask = select_electrons(arrs, region_wp["electron"])
        lepton_summary = summarize_leptons(arrs, region_mu_mask, region_el_mask)
        veto_summary = summarize_lepton_counts(arrs, veto_mu_mask, veto_el_mask, "Veto")
        control_summary = summarize_lepton_counts(arrs, control_mu_mask, control_el_mask, "Control")
        if bool(region_cfg.get("loose_os_dilepton_mass_region", False)) and do_dy_clean:
            region_keep = loose_os_dilepton_mass_keep(
                arrs,
                lepton=dy_lepton,
                muon_cfg=region_wp["muon"],
                electron_cfg=region_wp["electron"],
                mass_window=region_cfg.get("z_mass_window", 20.0),
            )
        else:
            region_keep = apply_region_selection(lepton_summary, region_cfg, veto_summary=veto_summary)
        arrs = arrs[region_keep]
        raw_jets_for_min_mt = {
            "pt": arrs["Jet_pt"],
            "eta": arrs["Jet_eta"],
            "phi": arrs["Jet_phi"],
            "id": arrs["Jet_jetId"],
        }
        trigger_passes = {name: values[region_keep] for name, values in trigger_passes.items()}
        lepton_summary = {name: values[region_keep] for name, values in lepton_summary.items()}
        veto_summary = {name: values[region_keep] for name, values in veto_summary.items()}
        control_summary = {name: values[region_keep] for name, values in control_summary.items()}
        cutflow["after_region"] += len(arrs)

        if len(arrs) == 0:
            continue

        # Optional DY cleaning (after triggers, still before kinematic preselection)
        zpt_reco = None
        mll_reco = None
        if do_dy_clean:
            arrs, zpt_reco, mll_reco, clean_keep = clean_dy_proxy(
                arrs,
                lepton=dy_lepton,
                dr_kill=dy_jet_dr_kill_value,
                lep_frac_min=dy_jet_lepton_fraction_min_value,
                muon_cfg=region_wp["muon"],
                electron_cfg=region_wp["electron"],
                Z_MASS_WINDOW=region_cfg.get("z_mass_window", 20.0),
                Z_PT_MIN=region_cfg.get("z_pt_min", 220.0),
            )
            trigger_passes = {name: values[clean_keep] for name, values in trigger_passes.items()}
            lepton_summary = {name: values[clean_keep] for name, values in lepton_summary.items()}
            veto_summary = {name: values[clean_keep] for name, values in veto_summary.items()}
            control_summary = {name: values[clean_keep] for name, values in control_summary.items()}
            raw_jets_for_min_mt = {name: values[clean_keep] for name, values in raw_jets_for_min_mt.items()}

        cutflow["after_dy_clean"] += len(arrs)

        if len(arrs) == 0:
            continue

        # Recompute region objects after any DY cleaning and before quality vetoes.
        region_mu_mask = select_muons(arrs, region_wp["muon"])
        region_el_mask = select_electrons(arrs, region_wp["electron"])
        photon_mask = select_photons(arrs, photon_cfg)
        photon_summary = summarize_photons(arrs, photon_mask)

        # JetID veto: inspect only jets after overlap cleaning against identified
        # leptons and candidate photons, while keeping the raw jets available for
        # region-specific physics variables.
        quality_overlap = combined_object_overlap_mask(
            arrs["Jet_eta"],
            arrs["Jet_phi"],
            arrs["Muon_eta"][region_mu_mask],
            arrs["Muon_phi"][region_mu_mask],
            arrs["Electron_eta"][region_el_mask],
            arrs["Electron_phi"][region_el_mask],
            arrs["Photon_eta"][photon_mask],
            arrs["Photon_phi"][photon_mask],
        )
        quality_jets = (
            (arrs["Jet_pt"] > pt_min_jet)
            & (abs(arrs["Jet_eta"]) < eta_max_jet)
            & (~quality_overlap)
        )
        bad_cleaned_jets = quality_jets & (arrs["Jet_jetId"] < 2)
        pass_cleaned_jet_id_veto = ~ak.to_numpy(ak.any(bad_cleaned_jets, axis=1))
        arrs = arrs[pass_cleaned_jet_id_veto]
        trigger_passes = {name: values[pass_cleaned_jet_id_veto] for name, values in trigger_passes.items()}
        lepton_summary = {name: values[pass_cleaned_jet_id_veto] for name, values in lepton_summary.items()}
        veto_summary = {name: values[pass_cleaned_jet_id_veto] for name, values in veto_summary.items()}
        control_summary = {name: values[pass_cleaned_jet_id_veto] for name, values in control_summary.items()}
        photon_summary = {name: values[pass_cleaned_jet_id_veto] for name, values in photon_summary.items()}
        raw_jets_for_min_mt = {
            name: values[pass_cleaned_jet_id_veto]
            for name, values in raw_jets_for_min_mt.items()
        }
        if zpt_reco is not None:
            zpt_reco = zpt_reco[pass_cleaned_jet_id_veto]
        if mll_reco is not None:
            mll_reco = mll_reco[pass_cleaned_jet_id_veto]
        cutflow["after_cleaned_jet_id_veto"] += len(arrs)

        if len(arrs) == 0:
            continue

        # Jet selection for physics variables.
        jets_pt  = arrs["Jet_pt"]
        jets_eta = arrs["Jet_eta"]
        jets_phi = arrs["Jet_phi"]
        jets_id = arrs["Jet_jetId"]
        jet_mask = (jets_pt > pt_min_jet) & (abs(jets_eta) < eta_max_jet) & (jets_id >= 2)
        jet_mask_ht5 = (jets_pt > pt_min_jet) & (abs(jets_eta) < 5.0) & (jets_id >= 2)

        jets_pt_sel  = jets_pt[jet_mask]
        jets_eta_sel = jets_eta[jet_mask]
        jets_phi_sel = jets_phi[jet_mask]
        jets_pt_ht5 = jets_pt[jet_mask_ht5]

        # sort selected jets
        order = ak.argsort(jets_pt_sel, axis=1, ascending=False)
        jets_pt_sel  = jets_pt_sel[order]
        jets_eta_sel = jets_eta_sel[order]
        jets_phi_sel = jets_phi_sel[order]

        nSel = ak.num(jets_pt_sel)
        HT = ak.sum(jets_pt_sel, axis=1, mask_identity=True)
        HT = ak.fill_none(HT, 0.0)
        HT = np.asarray(HT, dtype="float32")
        HT5 = ak.sum(jets_pt_ht5, axis=1, mask_identity=True)
        HT5 = ak.fill_none(HT5, 0.0)
        HT5 = np.asarray(HT5, dtype="float32")

        # MET and hard MET. In cleaned DY proxy events, PuppiMET has already had
        # the dilepton system propagated into it and jets have already been cleaned.
        met_pt  = np.asarray(arrs["PuppiMET_pt"], dtype="float32")
        met_phi = np.asarray(arrs["PuppiMET_phi"], dtype="float32")

        # MHT / hard MET computed from selected fiducial analysis jets.
        mht_pt, mht_phi, _, _ = compute_mht(
            jets_pt_sel,
            jets_phi_sel,
            jets_eta_sel,
            pt_min=pt_min_jet,
            eta_max=eta_max_jet,
        )

        if do_dy_clean:
            hadronic_recoil_pt = met_pt.copy()
            hadronic_recoil_phi = met_phi.copy()
            hard_recoil_pt = mht_pt.copy()
            hard_recoil_phi = mht_phi.copy()
        else:
            region_mu_mask = select_muons(arrs, region_wp["muon"])
            region_el_mask = select_electrons(arrs, region_wp["electron"])
            lep_pt = ak.concatenate(
                [arrs["Muon_pt"][region_mu_mask], arrs["Electron_pt"][region_el_mask]],
                axis=1,
            )
            lep_phi = ak.concatenate(
                [arrs["Muon_phi"][region_mu_mask], arrs["Electron_phi"][region_el_mask]],
                axis=1,
            )
            hadronic_recoil_pt, hadronic_recoil_phi = compute_hadronic_recoil(met_pt, met_phi, lep_pt, lep_phi)
            hard_recoil_pt, hard_recoil_phi = compute_hadronic_recoil(mht_pt, mht_phi, lep_pt, lep_phi)

        # Baseline selections are anchored to hard MET/MHT. Normal MET and
        # normal recoil remain diagnostic branches only. In DY-cleaned regions
        # the default MinMT variables use the cleaned jet collection; raw-jet
        # aliases remain available for debugging lepton-jet artifacts.
        axis_pt = mht_pt
        jets_for_min_mt = raw_jets_for_min_mt
        if do_dy_clean:
            jets_for_min_mt = {
                "pt": arrs["Jet_pt"],
                "eta": arrs["Jet_eta"],
                "phi": arrs["Jet_phi"],
                "id": arrs["Jet_jetId"],
            }
        min_mt_raw = compute_min_jet_mt(
            raw_jets_for_min_mt["pt"],
            raw_jets_for_min_mt["phi"],
            raw_jets_for_min_mt["eta"],
            raw_jets_for_min_mt["id"],
            met_pt,
            met_phi,
            pt_min=pt_min_jet,
            eta_max=eta_max_jet,
        )
        min_mt_raw_hardmet = compute_min_jet_mt(
            raw_jets_for_min_mt["pt"],
            raw_jets_for_min_mt["phi"],
            raw_jets_for_min_mt["eta"],
            raw_jets_for_min_mt["id"],
            mht_pt,
            mht_phi,
            pt_min=pt_min_jet,
            eta_max=eta_max_jet,
        )
        min_mt = compute_min_jet_mt(
            jets_for_min_mt["pt"],
            jets_for_min_mt["phi"],
            jets_for_min_mt["eta"],
            jets_for_min_mt["id"],
            met_pt,
            met_phi,
            pt_min=pt_min_jet,
            eta_max=eta_max_jet,
        )
        min_mt_hardmet = compute_min_jet_mt(
            jets_for_min_mt["pt"],
            jets_for_min_mt["phi"],
            jets_for_min_mt["eta"],
            jets_for_min_mt["id"],
            mht_pt,
            mht_phi,
            pt_min=pt_min_jet,
            eta_max=eta_max_jet,
        )
        lepton_mt_met = compute_transverse_mass(
            lepton_summary["Lepton1_pt"],
            lepton_summary["Lepton1_phi"],
            met_pt,
            met_phi,
        )
        lepton_mt_hardmet = compute_transverse_mass(
            lepton_summary["Lepton1_pt"],
            lepton_summary["Lepton1_phi"],
            mht_pt,
            mht_phi,
        )
        
        pass_pre = (
            (axis_pt > float(baseline_cfg["ptmiss_min"]))
            & (HT > float(baseline_cfg["ht_min"]))
        )
        if require_jet:
            pass_pre = pass_pre & (nSel > 0)
        
        # Apply preselection mask consistently to everything derived pre-mask
        arrs = arrs[pass_pre]
        if zpt_reco is not None:
            zpt_reco = zpt_reco[pass_pre]
        if mll_reco is not None:
            mll_reco = mll_reco[pass_pre]
        trigger_passes = {name: values[pass_pre] for name, values in trigger_passes.items()}
        lepton_summary = {name: values[pass_pre] for name, values in lepton_summary.items()}
        
        met_pt  = met_pt[pass_pre]
        met_phi = met_phi[pass_pre]
        mht_pt  = mht_pt[pass_pre]
        mht_phi = mht_phi[pass_pre]
        HT      = HT[pass_pre]
        HT5     = HT5[pass_pre]
        hadronic_recoil_pt = hadronic_recoil_pt[pass_pre]
        hadronic_recoil_phi = hadronic_recoil_phi[pass_pre]
        hard_recoil_pt = hard_recoil_pt[pass_pre]
        hard_recoil_phi = hard_recoil_phi[pass_pre]
        min_mt = min_mt[pass_pre]
        min_mt_hardmet = min_mt_hardmet[pass_pre]
        min_mt_raw = min_mt_raw[pass_pre]
        min_mt_raw_hardmet = min_mt_raw_hardmet[pass_pre]
        lepton_mt_met = lepton_mt_met[pass_pre]
        lepton_mt_hardmet = lepton_mt_hardmet[pass_pre]
        raw_jets_for_min_mt = {
            name: values[pass_pre]
            for name, values in raw_jets_for_min_mt.items()
        }
        photon_summary = {name: values[pass_pre] for name, values in photon_summary.items()}
        veto_summary = {name: values[pass_pre] for name, values in veto_summary.items()}
        control_summary = {name: values[pass_pre] for name, values in control_summary.items()}
        
        if len(arrs) == 0:
            continue

        cutflow["after_preselection"] += len(arrs)
        HT_over_hardMET = safe_ratio(HT, mht_pt)
        HT5_over_HT = safe_ratio(HT5, HT)
        hardMET_minus_PuppiMET = (mht_pt - met_pt).astype("float32")
        hardMET_minus_TradMET = hardMET_minus_PuppiMET
        
        # Now define axis_phi AFTER masking so it matches event counts.
        axis_phi = mht_phi
        
        # Recompute selected jets after preselection mask
        jets_pt_sel  = jets_pt_sel[pass_pre]
        jets_eta_sel = jets_eta_sel[pass_pre]
        jets_phi_sel = jets_phi_sel[pass_pre]
        nSel = ak.num(jets_pt_sel)
        
        # pad jets
        jets_pt_pad  = ak.pad_none(jets_pt_sel,  n_leading_jets, clip=True)
        jets_eta_pad = ak.pad_none(jets_eta_sel, n_leading_jets, clip=True)
        jets_phi_pad = ak.pad_none(jets_phi_sel, n_leading_jets, clip=True)
        
        jets_pt_np  = np.asarray(ak.fill_none(jets_pt_pad,  0.0), dtype="float32")
        jets_eta_np = np.asarray(ak.fill_none(jets_eta_pad, 0.0), dtype="float32")
        jets_phi_np = np.asarray(ak.fill_none(jets_phi_pad, 0.0), dtype="float32")
        
        # dphi wrt chosen axis
        dphi = wrap_to_pi(jets_phi_np - axis_phi[:, None]).astype("float32")


        # Generator diagnostics for MC. These stay zero for data and are meant for
        # stitching/diagnostic plots, not data-facing selections.
        if not is_data:
            genZpt = compute_genZpt(arrs["GenPart_pdgId"], arrs["GenPart_pt"], arrs["GenPart_statusFlags"])
            if "LHE_Vpt" in arrs.fields:
                genBosonPt = np.asarray(ak.to_numpy(arrs["LHE_Vpt"]), dtype="float32")
            else:
                genBosonPt = compute_genBosonPt(arrs["GenPart_pdgId"], arrs["GenPart_pt"], arrs["GenPart_statusFlags"])
            genHT = compute_genHT(arrs, pt_min=pt_min_jet, eta_max=5.0)
            genBinVar = np.where(genBosonPt > 0.0, genBosonPt, genHT).astype("float32")
        else:
            genZpt = np.zeros(len(arrs), dtype="float32")
            genBosonPt = np.zeros(len(arrs), dtype="float32")
            genHT = np.zeros(len(arrs), dtype="float32")
            genBinVar = np.zeros(len(arrs), dtype="float32")

        # Flat output
        flat = {
            "run": np.asarray(arrs["run"], dtype="uint32"),
            "luminosityBlock": np.asarray(arrs["luminosityBlock"], dtype="uint32"),
            "event": np.asarray(arrs["event"], dtype="uint64"),
            "nJet": np.asarray(arrs["nJet"], dtype="int32"),
            "nJetSelected": np.asarray(ak.to_numpy(nSel), dtype="int32"),
            "PuppiMET_pt": met_pt.astype("float32"),
            "PuppiMET_phi": met_phi.astype("float32"),
            "MHT_pt": mht_pt.astype("float32"),
            "MHT_phi": mht_phi.astype("float32"),
            "hardMET_pt": mht_pt.astype("float32"),
            "hardMET_phi": mht_phi.astype("float32"),
            "TradMET_pt": met_pt.astype("float32"),
            "TradMET_phi": met_phi.astype("float32"),
            "HT": HT.astype("float32"),
            "HT5": HT5.astype("float32"),
            "HT_over_hardMET": HT_over_hardMET,
            "HT5_over_HT": HT5_over_HT,
            "ptmiss": met_pt.astype("float32"),
            "ptmiss_phi": met_phi.astype("float32"),
            "MinMT": min_mt.astype("float32"),
            "MinMT_MET": min_mt.astype("float32"),
            "MinMT_hardMET": min_mt_hardmet.astype("float32"),
            "minMtJetsNormalMET": min_mt.astype("float32"),
            "minMtJetsHardMET": min_mt_hardmet.astype("float32"),
            "MinMT_rawJets_MET": min_mt_raw.astype("float32"),
            "MinMT_rawJets_hardMET": min_mt_raw_hardmet.astype("float32"),
            "minMtRawJetsNormalMET": min_mt_raw.astype("float32"),
            "minMtRawJetsHardMET": min_mt_raw_hardmet.astype("float32"),
            "min_mT": min_mt.astype("float32"),
            "min_mT_hardMET": min_mt_hardmet.astype("float32"),
            "MT_lepton_MET": lepton_mt_met.astype("float32"),
            "MT_lepton_hardMET": lepton_mt_hardmet.astype("float32"),
            "LeptonMT": lepton_mt_met.astype("float32"),
            "LeptonMT_hardMET": lepton_mt_hardmet.astype("float32"),
            "hadronicRecoil_pt": hadronic_recoil_pt.astype("float32"),
            "hadronicRecoil_phi": hadronic_recoil_phi.astype("float32"),
            "TradRecoil_pt": hadronic_recoil_pt.astype("float32"),
            "TradRecoil_phi": hadronic_recoil_phi.astype("float32"),
            "recoil_pt": hard_recoil_pt.astype("float32"),
            "recoil_phi": hard_recoil_phi.astype("float32"),
            "hardRecoil_pt": hard_recoil_pt.astype("float32"),
            "hardRecoil_phi": hard_recoil_phi.astype("float32"),
            "hardMET_minus_PuppiMET": hardMET_minus_PuppiMET,
            "hardMET_minus_TradMET": hardMET_minus_TradMET,
            "genZpt": genZpt,
            "genBosonPt": genBosonPt,
            "genHT": genHT,
            "genBinVar": genBinVar,
            **lepton_summary,
            **veto_summary,
            **control_summary,
            **photon_summary,
            "passEventFilters": np.ones(len(arrs), dtype=bool),
            "passCleanedJetIDVeto": np.ones(len(arrs), dtype=bool),
            "passAnalysisTrigger": trigger_passes[trigger_mode].astype(bool) if trigger_mode in trigger_passes else np.ones(len(arrs), dtype=bool),
            "passMETTrigger": trigger_passes["met"].astype(bool),
            "passMETNoMuTrigger": trigger_passes["met_no_mu"].astype(bool),
            "passMuonControlTrigger": trigger_passes["muon_control"].astype(bool),
            "passElectronControlTrigger": trigger_passes["electron_control"].astype(bool),
        }


        # (cleaned) Z pT if DY cleaning
        if do_dy_clean and zpt_reco is not None:
            flat["Z_pt_reco"] = np.asarray(zpt_reco, dtype="float32")
            flat["mLL"] = np.asarray(mll_reco, dtype="float32")

        for j in range(n_leading_jets):
            flat[f"Jet{j+1}_pt"]   = jets_pt_np[:, j]
            flat[f"Jet{j+1}_eta"]  = jets_eta_np[:, j]
            flat[f"Jet{j+1}_phi"]  = jets_phi_np[:, j]
            flat[f"Jet{j+1}_dphi"] = dphi[:, j]

        # accumulate
        for k, v in flat.items():
            acc.setdefault(k, []).append(v)

    if files and file_stats["n_files_processed"] == 0:
        raise RuntimeError(
            "No input files were processed successfully. "
            f"total={file_stats['n_files_total']} failed={file_stats['n_files_failed']} "
            f"missing_branches={file_stats['n_files_missing_branches']}. "
            "Refusing to write a nominal skim with zero raw events; check XRootD/DAS access and resubmit."
        )
    if files and n_raw_total == 0:
        raise RuntimeError(
            "Input file list was nonempty but the skim saw nRaw=0. "
            "Refusing to write a nominal skim because this usually means all NanoAOD reads failed."
        )

    # concatenate and write
    with uproot.recreate(str(out_file)) as fout:
        # tCounter (MC only)
        if not is_data:
            one = np.concatenate(acc.get("__counter_one__", []), axis=0) if acc.get("__counter_one__") else np.zeros(0, dtype="uint8")
            fout["tCounter"] = {"one": one}

        # tEvent
        # remove internal keys
        if "__counter_one__" in acc:
            acc.pop("__counter_one__", None)

        if not acc:
            fout["tEvent"] = empty_output_arrays(
                n_leading_jets=n_leading_jets,
                do_dy_clean=do_dy_clean,
            )
        else:
            out = {k: np.concatenate(v, axis=0) for k, v in acc.items()}
            n_out = len(next(iter(out.values())))
            for name, dtype in output_schema(n_leading_jets, do_dy_clean).items():
                out.setdefault(name, np.zeros(n_out, dtype=dtype))
            fout["tEvent"] = out

        # tMeta
        meta = {
            "isData": np.array([1 if is_data else 0], dtype="int32"),
            "xsec_pb": np.array([0.0 if is_data else float(xsec_pb)], dtype="float32"),
            "nRaw": np.array([int(n_raw_total)], dtype="int64"),
            "nAfterTrigger": np.array([int(cutflow["after_trigger"])], dtype="int64"),
            "nAfterLumiMask": np.array([int(cutflow["after_lumi_mask"])], dtype="int64"),
            "nAfterEventFilters": np.array([int(cutflow["after_event_filters"])], dtype="int64"),
            "nAfterRegion": np.array([int(cutflow["after_region"])], dtype="int64"),
            "nAfterDYClean": np.array([int(cutflow["after_dy_clean"])], dtype="int64"),
            "nAfterCleanedJetIDVeto": np.array([int(cutflow["after_cleaned_jet_id_veto"])], dtype="int64"),
            "nAfterPreselection": np.array([int(cutflow["after_preselection"])], dtype="int64"),
            "schemaVersion": np.array([SCHEMA_VERSION], dtype="int32"),
            "nFilesTotal": np.array([int(file_stats["n_files_total"])], dtype="int32"),
            "nFilesProcessed": np.array([int(file_stats["n_files_processed"])], dtype="int32"),
            "nFilesFailed": np.array([int(file_stats["n_files_failed"])], dtype="int32"),
            "nFilesMissingBranches": np.array([int(file_stats["n_files_missing_branches"])], dtype="int32"),
            "nFilesWithJetID": np.array([int(file_stats["n_files_with_jet_id"])], dtype="int32"),
            "nFilesWithoutJetID": np.array([int(file_stats["n_files_without_jet_id"])], dtype="int32"),
        }
        fout["tMeta"] = meta

    metadata = {
        "schema_version": SCHEMA_VERSION,
        "is_data": bool(is_data),
        "xsec_pb": 0.0 if is_data else float(xsec_pb),
        "axis": axis.upper(),
        "era": era,
        "region": region_name,
        "pt_min_jet": float(pt_min_jet),
        "eta_max_jet": float(eta_max_jet),
        "n_leading_jets": int(n_leading_jets),
        "do_dy_clean": bool(do_dy_clean),
        "dy_lepton": dy_lepton if do_dy_clean else None,
        "dy_jet_dr_kill": dy_jet_dr_kill_value if do_dy_clean else None,
        "dy_jet_lepton_fraction_min": dy_jet_lepton_fraction_min_value if do_dy_clean else None,
        "selection_wp": region_wp_name,
        "ht_definition": "HT uses analysis jets with pt > pt_min_jet, abs(eta) < eta_max_jet, and Jet_jetId >= 2 after lepton/photon overlap cleaning as configured",
        "ht5_definition": "HT5 uses jets with pt > pt_min_jet, abs(eta) < 5.0, and Jet_jetId >= 2; diagnostic only",
        "gen_ht_definition": "genHT uses LHE_HT when present; otherwise GenJet pt > pt_min_jet and abs(eta) < 5.0",
        "baseline_axis_policy": "hardMET/MHT only; normal PuppiMET and normal recoil are diagnostics and are not used for baseline cuts",
        "control_muon_iso_policy": "control muons use the isolation policy encoded in their working point; the dilepton_proxy WP used by cr2l_mumu has min_pf_iso_id=0 and therefore applies no isolation",
        "dilepton_proxy_muon_policy": "cr2l_mumu uses looseId muons with no isolation and no practical pT/eta restriction; when loose_os_dilepton_mass_region is enabled, the region requires an OS dimuon in the Z mass window instead of exactly two selected/veto muons",
        "loose_os_dilepton_mass_region": bool(region_cfg.get("loose_os_dilepton_mass_region", False)),
        "tradmet_alias_policy": "TradMET_pt/phi are aliases of the traditional PuppiMET_pt/phi after any region-specific cleaning; ptmiss is retained as a compatibility alias",
        "recoil_alias_policy": "recoil_pt/phi are the hard-MET recoil; TradRecoil_pt/phi are the traditional-MET recoil",
        "dy_cleaning_contract": (
            "In do_dy_clean regions, clean_dy_proxy first adds selected dilepton vectors into PuppiMET "
            "and removes lepton-dominated jets. HT, HT5, hardMET/MHT, TradMET/ptmiss, recoil, TradRecoil, "
            "nJetSelected, leading Jet1-4 kinematics, jet dphi, and default MinMT variables are then computed "
            "from those cleaned event collections. Raw-jet MinMT aliases are kept separately."
        ),
        "baseline_extra_ht_gt_hardmet": False,
        "min_mt_jets": "region-appropriate fiducial jets: DY-cleaned regions use cleaned jets, non-DY regions use pre-cleaning jets; raw-jet aliases are written explicitly",
        "jet_id_policy": "use Jet_jetId when present; if absent, record unavailability and assume pass",
        "lumi_mask": lumi_mask_path or None,
        "apply_triggers": bool(apply_triggers),
        "trigger_mode": trigger_mode,
        "trigger_branches_seen": {name: sorted(paths) for name, paths in trigger_branches_seen.items()},
        "event_filters_seen": sorted(event_filters_seen),
        "event_filters_missing": sorted(event_filters_missing),
        **file_stats,
        **{f"n_{k}": int(v) for k, v in cutflow.items()},
    }
    write_sidecars(out_file, cutflow, metadata)


def main():
    
    # Build file list
    files = []
    if args.inputList:
        with open(args.inputList) as f:
            files = [ln.strip() for ln in f if ln.strip()]
    elif args.dasDataset:
        store_files = das_list_files(args.dasDataset, instance="prod/global")
        # prefix redirector for remote access
        files = [args.redirector.rstrip("/") + "//" + sf.lstrip("/") for sf in store_files]
        print('files', files[:3])
    else:
        raise RuntimeError("Provide --inputList or --dasDataset")

    if args.maxFiles and args.maxFiles > 0:
        files = files[:args.maxFiles]
    # Default trigger regex lists
    met_rgx = args.metTrigRegex if args.metTrigRegex else None
    ele_rgx = args.eleTrigRegex if args.eleTrigRegex else None

    if args.diagnosticKeepAll:
        skim_diagnostic_keep_all(
            files=files,
            out_file=args.outFile,
            is_data=args.isData,
            xsec_pb=xsec_pb,
            do_dy_clean=args.doDYClean,
            dy_lepton=args.dyLepton,
            n_leading_jets=args.nLeadingJets,
            met_trig_regex=met_rgx,
            ele_trig_regex=ele_rgx,
            apply_triggers=args.applyTriggers,
            pt_min_jet=args.ptMinJet,
            eta_max_jet=args.etaMaxJet,
            region_name=args.region,
            config_dir=args.configDir,
            era=args.era,
            lumi_mask_path=args.lumiMask,
            dy_jet_dr_kill=args.dyJetDrKill,
            dy_jet_lepton_fraction_min=args.dyJetLeptonFractionMin,
        )
        print('just created diagnostic skim', args.outFile)
        return

    skim_files(
        files=files,
        out_file=args.outFile,
        is_data=args.isData,
        xsec_pb=xsec_pb,
        do_dy_clean=args.doDYClean,
        dy_lepton=args.dyLepton,
        axis=args.axis,
        n_leading_jets=args.nLeadingJets,
        met_trig_regex=met_rgx,
        ele_trig_regex=ele_rgx,
        apply_triggers=args.applyTriggers,
        pt_min_jet=args.ptMinJet,
        eta_max_jet=args.etaMaxJet,
        region_name=args.region,
        config_dir=args.configDir,
        era=args.era,
        lumi_mask_path=args.lumiMask,
        dy_jet_dr_kill=args.dyJetDrKill,
        dy_jet_lepton_fraction_min=args.dyJetLeptonFractionMin,
    )
    print('just created', args.outFile)


if __name__ == "__main__":
    main()
    

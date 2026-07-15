#!/usr/bin/env python3
"""
Detector-diagnostic plots for events failing at least one MET filter.

The script is intentionally two-pass friendly:
  1. build-filelist: make a reproducible small data file list
  2. order: measure inclusive fail counts and define rarest-first ownership
  3. plot: draw data totals and a stack of exclusive filter-fail categories
"""

import argparse
import datetime as dt
import glob
import hashlib
import json
import math
import os
import random
import re
import shlex
import signal
import subprocess
import sys
from array import array
from contextlib import contextmanager
from pathlib import Path

import awkward as ak
import numpy as np
import ROOT
import uproot

from analysis_config import load_regions, load_triggers


ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetErrorX(0)

PALETTE = [
    "#5790FC", "#F89C20", "#E42536", "#964A8B", "#9C9CA1",
    "#7A21DD", "#92DADD", "#1A85FF", "#D41159", "#40B0A6",
    "#FFC107", "#8F80F9",
]

FILTER_LABEL_OVERRIDES = {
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


class FileReadTimeout(RuntimeError):
    pass


@contextmanager
def file_read_timeout(seconds):
    seconds = int(seconds or 0)
    if seconds <= 0:
        yield
        return

    previous = signal.getsignal(signal.SIGALRM)

    def _raise_timeout(_signum, _frame):
        raise FileReadTimeout(f"file read exceeded {seconds}s")

    signal.signal(signal.SIGALRM, _raise_timeout)
    signal.alarm(seconds)
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


def expand_env(obj):
    if isinstance(obj, dict):
        return {key: expand_env(value) for key, value in obj.items()}
    if isinstance(obj, list):
        return [expand_env(value) for value in obj]
    if isinstance(obj, str):
        return os.path.expandvars(obj)
    return obj


def load_config(path):
    with open(path) as fp:
        config = expand_env(json.load(fp))
    config["_config_path"] = str(path)
    return config


def write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fp:
        json.dump(payload, fp, indent=2, sort_keys=True)
        fp.write("\n")


def root_color(hex_color):
    return ROOT.TColor.GetColor(hex_color)


def filter_label(name):
    if name in FILTER_LABEL_OVERRIDES:
        return FILTER_LABEL_OVERRIDES[name]
    label = name
    if label.startswith("Flag_"):
        label = label[5:]
    label = label.replace("Filter", "").replace("_", " ")
    label = label.replace("globalSuperTightHalo2016", "Halo2016")
    label = label.replace("EcalDeadCellTriggerPrimitive", "EcalDeadCellTP")
    return label


def rewrite_redirector(path, redirector):
    if not redirector:
        return path
    if "/store/" not in path:
        return path
    store_path = "/store/" + path.split("/store/", 1)[1]
    return redirector.rstrip("/") + "/" + store_path


@contextmanager
def staged_input_file(config, path):
    path = rewrite_redirector(path, config.get("runtime_redirector", ""))
    if not config.get("stage_inputs", False) or not str(path).startswith("root://"):
        yield path
        return

    stage_dir = Path(config.get("stage_dir", "tmp_codex/met_filter_stage"))
    stage_dir.mkdir(parents=True, exist_ok=True)
    digest = hashlib.md5(path.encode("utf-8")).hexdigest()[:12]
    local_path = stage_dir / f"{os.getpid()}_{digest}_{Path(path).name}"
    try:
        print(f"[INFO] Staging {path} -> {local_path}", flush=True)
        if config.get("xrdcp_setup", "").lower() == "cmssw":
            command = (
                "source /cvmfs/cms.cern.ch/cmsset_default.sh && "
                "cmsenv && "
                f"xrdcp -f {shlex.quote(path)} {shlex.quote(str(local_path))}"
            )
            subprocess.run(
                ["bash", "-lc", command],
                check=True,
                timeout=int(config.get("xrdcp_timeout", 300)),
            )
        else:
            subprocess.run(
                ["xrdcp", "-f", path, str(local_path)],
                check=True,
                timeout=int(config.get("xrdcp_timeout", 300)),
            )
        yield str(local_path)
    finally:
        try:
            if local_path.exists():
                local_path.unlink()
                print(f"[INFO] Removed staged file {local_path}", flush=True)
        except Exception as exc:
            print(f"[WARN] Could not remove staged file {local_path}: {exc}", flush=True)


def read_lines(path):
    with open(path) as fp:
        return [line.strip() for line in fp if line.strip() and not line.lstrip().startswith("#")]


def das_files(dataset, redirector):
    query = f"file dataset={dataset}"
    out = subprocess.check_output(["dasgoclient", "-query", query], text=True)
    return [redirector.rstrip("/") + "/" + line.strip().lstrip("/") for line in out.splitlines() if line.strip()]


def input_candidates(config):
    candidates = []
    for pattern in config.get("source_filelists", []):
        for path in sorted(glob.glob(pattern)):
            candidates.extend(read_lines(path))

    redirector = config.get("redirector", "")
    for dataset in config.get("datasets", []):
        candidates.extend(das_files(dataset, redirector or "root://cmsxrootd.fnal.gov/"))

    candidates = sorted(set(rewrite_redirector(path, config.get("rewrite_redirector", "")) for path in candidates))
    if not candidates:
        raise RuntimeError("No input files found from source_filelists or datasets.")
    return candidates


def selected_input_candidates(config):
    candidates = input_candidates(config)

    rng = random.Random(int(config.get("seed", 260620)))
    rng.shuffle(candidates)
    max_files = int(config.get("max_files", 0))
    max_files_fraction = float(config.get("max_files_fraction", 0.0) or 0.0)
    if max_files <= 0 and max_files_fraction > 0.0:
        if max_files_fraction > 1.0:
            raise ValueError(f"max_files_fraction must be <= 1.0, got {max_files_fraction}")
        max_files = max(1, int(round(len(candidates) * max_files_fraction)))
    if max_files > 0:
        candidates = candidates[:max_files]
    return candidates


def build_filelist(config, force=False):
    output = Path(config["input_filelist"])
    if output.exists() and not force:
        print(f"[OK] Reusing existing file list: {output}")
        return output

    total_candidates = len(input_candidates(config))
    candidates = selected_input_candidates(config)

    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w") as fp:
        fp.write("\n".join(candidates))
        fp.write("\n")
    fraction = len(candidates) / total_candidates if total_candidates else 0.0
    print(f"[DONE] Wrote {len(candidates)} input file(s) to {output} from {total_candidates} candidate file(s) ({fraction:.4%}).")
    return output


def apply_lumi_estimate(config):
    if not config.get("estimate_lumi_from_file_fraction", False):
        return config
    try:
        total_candidates = len(input_candidates(config))
    except Exception as exc:
        print(f"[WARN] Could not estimate file-fraction luminosity: {exc}")
        return config
    selected = len(configured_files(config))
    if total_candidates <= 0 or selected <= 0:
        return config
    full_lumi_fb = float(config.get("official_2024_lumi_fb", config.get("full_lumi_fb", config.get("lumi_fb", 0.0))))
    estimated_lumi_fb = full_lumi_fb * selected / total_candidates
    config["estimated_lumi_fb"] = estimated_lumi_fb
    config["input_file_fraction"] = selected / total_candidates
    config["lumi_label"] = f"{estimated_lumi_fb:.2f} fb^{{-1}} ({selected}/{total_candidates}#times{full_lumi_fb:.1f} fb^{{-1}})"
    config["energy_label"] = config.get("energy_label", "13.6 TeV")
    print(
        f"[INFO] Luminosity estimate: {estimated_lumi_fb:.4f} fb^-1 = "
        f"{full_lumi_fb:.1f} fb^-1 * {selected}/{total_candidates}.",
        flush=True,
    )
    return config


def pick_trigger_branches(keys, trigger_family):
    exact = [name for name in trigger_family.get("exact_names", []) if name in keys]
    regex = []
    for pattern in trigger_family.get("regex", []):
        compiled = re.compile(pattern)
        regex.extend(sorted(name for name in keys if compiled.fullmatch(name) or compiled.match(name)))
    return sorted(set(exact + regex))


def needed_branches(keys, filter_names, trigger_names):
    branches = [
        "PuppiMET_pt", "PuppiMET_phi",
        "Jet_pt", "Jet_eta", "Jet_phi",
        "Muon_pt", "Muon_eta", "Muon_looseId", "Muon_pfIsoId",
        "Electron_pt", "Electron_eta", "Electron_cutBased",
    ]
    branches.extend(name for name in filter_names if name in keys)
    branches.extend(name for name in trigger_names if name in keys)
    return sorted(set(branches))


def delta_phi(phi1, phi2):
    return np.abs(np.arctan2(np.sin(phi1 - phi2), np.cos(phi1 - phi2)))


def leading_or_nan(jagged, index):
    vals = ak.to_numpy(ak.fill_none(ak.pad_none(jagged, index + 1, axis=1)[:, index], np.nan))
    return vals.astype(float)


def min_mt(jet_pt, jet_phi, met_pt, met_phi):
    mt = np.sqrt(np.maximum(0.0, 2.0 * jet_pt * met_pt * (1.0 - np.cos(jet_phi - met_phi))))
    return ak.to_numpy(ak.fill_none(ak.min(mt, axis=1), np.nan)).astype(float)


def arrays_to_payload(arrays, config, filter_names, trigger_names):
    n_events = len(arrays["PuppiMET_pt"])
    if n_events == 0:
        return None

    jet_pt = arrays["Jet_pt"]
    jet_eta = arrays["Jet_eta"]
    jet_phi = arrays["Jet_phi"]
    pt_min = float(config.get("jet_pt_min", 30.0))
    eta_max = float(config.get("jet_eta_max", 2.5))

    selected = (jet_pt > pt_min) & (abs(jet_eta) < eta_max)
    selected5 = (jet_pt > pt_min) & (abs(jet_eta) < 5.0)
    sel_pt = jet_pt[selected]
    sel_eta = jet_eta[selected]
    sel_phi = jet_phi[selected]

    ht = ak.to_numpy(ak.sum(sel_pt, axis=1)).astype(float)
    ht5 = ak.to_numpy(ak.sum(jet_pt[selected5], axis=1)).astype(float)
    hard_x = ak.to_numpy(ak.sum(sel_pt * np.cos(sel_phi), axis=1)).astype(float)
    hard_y = ak.to_numpy(ak.sum(sel_pt * np.sin(sel_phi), axis=1)).astype(float)
    hardmet_pt = np.hypot(hard_x, hard_y)
    hardmet_phi = np.arctan2(-hard_y, -hard_x)
    tradmet_pt = ak.to_numpy(arrays["PuppiMET_pt"]).astype(float)
    tradmet_phi = ak.to_numpy(arrays["PuppiMET_phi"]).astype(float)

    njet = ak.to_numpy(ak.num(sel_pt, axis=1)).astype(float)
    mu = (arrays["Muon_pt"] > 20.0) & (abs(arrays["Muon_eta"]) < 2.4)
    if "Muon_looseId" in arrays.fields:
        mu = mu & ak.values_astype(arrays["Muon_looseId"], bool)
    if "Muon_pfIsoId" in arrays.fields:
        mu = mu & (arrays["Muon_pfIsoId"] >= 1)
    el = (arrays["Electron_pt"] > 20.0) & (abs(arrays["Electron_eta"]) < 2.5)
    if "Electron_cutBased" in arrays.fields:
        el = el & (arrays["Electron_cutBased"] >= 2)
    nlep = ak.to_numpy(ak.num(arrays["Muon_pt"][mu], axis=1) + ak.num(arrays["Electron_pt"][el], axis=1))

    trigger_mask = np.ones(n_events, dtype=bool)
    if config.get("apply_trigger", True):
        trigger_mask = np.zeros(n_events, dtype=bool)
        for name in trigger_names:
            if name in arrays.fields:
                trigger_mask |= ak.to_numpy(arrays[name]).astype(bool)

    baseline = trigger_mask
    if config.get("apply_lepton_veto", True):
        baseline &= nlep == 0
    if config.get("hardmet_min") is not None:
        baseline &= hardmet_pt >= float(config["hardmet_min"])
    if config.get("ht_min") is not None:
        baseline &= ht >= float(config["ht_min"])

    filter_fail = {}
    any_fail = np.zeros(n_events, dtype=bool)
    for name in filter_names:
        if name not in arrays.fields:
            continue
        failed = ~ak.to_numpy(arrays[name]).astype(bool)
        filter_fail[name] = failed & baseline
        any_fail |= filter_fail[name]

    variables = {
        "hardMET_pt": hardmet_pt,
        "TradMET_pt": tradmet_pt,
        "HT": ht,
        "HT5": ht5,
        "HT_over_hardMET": np.divide(ht, hardmet_pt, out=np.full_like(ht, np.nan), where=hardmet_pt > 0),
        "HT5_over_HT": np.divide(ht5, ht, out=np.full_like(ht5, np.nan), where=ht > 0),
        "nJetSelected": njet,
        "MinMT_hardMET": min_mt(jet_pt, jet_phi, hardmet_pt, hardmet_phi),
        "MinMT_TradMET": min_mt(jet_pt, jet_phi, tradmet_pt, tradmet_phi),
        "hardMET_minus_TradMET": hardmet_pt - tradmet_pt,
    }
    for idx in range(4):
        tag = f"Jet{idx + 1}"
        variables[f"{tag}_pt"] = leading_or_nan(sel_pt, idx)
        variables[f"{tag}_eta"] = leading_or_nan(sel_eta, idx)
        phi = leading_or_nan(sel_phi, idx)
        variables[f"{tag}_dphi"] = delta_phi(phi, hardmet_phi)

    pass_all_filters = baseline & ~any_fail

    return {
        "baseline": baseline,
        "any_fail": any_fail,
        "pass_all_filters": pass_all_filters,
        "filter_fail": filter_fail,
        "variables": variables,
    }


def configured_filters_and_triggers(config):
    regions = load_regions(config.get("config_dir", "configs"))
    filter_names = list(config.get("filters") or regions["event_filters"])
    triggers = load_triggers(config.get("config_dir", "configs"))
    trigger_family = triggers["families"][config.get("trigger_family", "met_or_met_no_mu")]
    return filter_names, trigger_family


def configured_files(config):
    files = read_lines(config["input_filelist"])
    if int(config.get("max_files", 0)) > 0:
        files = files[: int(config["max_files"])]
    return files


def iter_payloads_for_file(config, path, filter_names, trigger_family):
    with staged_input_file(config, path) as readable_path:
        open_kwargs = {"timeout": int(config.get("timeout", 300)), "num_workers": 1}
        if str(readable_path).startswith("root://"):
            open_kwargs["handler"] = uproot.source.xrootd.XRootDSource
        with uproot.open(readable_path, **open_kwargs) as root_file:
            if "Events" not in root_file:
                raise RuntimeError("missing Events tree")
            tree = root_file["Events"]
            keys = set(tree.keys())
            trigger_names = pick_trigger_branches(keys, trigger_family)
            branches = needed_branches(keys, filter_names, trigger_names)
            present_filters = [name for name in filter_names if name in keys]
            if not present_filters:
                raise RuntimeError("none of the configured MET filter branches is present")
            for arrays in tree.iterate(branches, step_size=config.get("step_size", "50 MB"), library="ak"):
                payload = arrays_to_payload(arrays, config, present_filters, trigger_names)
                if payload is not None:
                    yield payload, present_filters


def iter_payloads(config):
    filter_names, trigger_family = configured_filters_and_triggers(config)
    files = configured_files(config)

    file_stats = {"total": len(files), "processed": 0, "failed": 0}
    max_failed_files = int(config.get("max_failed_files", 0) or 0)
    for path in files:
        try:
            timeout = int(config.get("timeout", 300))
            with file_read_timeout(timeout):
                for payload, present_filters in iter_payloads_for_file(config, path, filter_names, trigger_family):
                    yield payload, present_filters
            file_stats["processed"] += 1
        except Exception as exc:
            file_stats["failed"] += 1
            print(f"[WARN] Skipping unreadable input file {path}: {exc}")
            if max_failed_files > 0 and file_stats["failed"] >= max_failed_files:
                print(f"[WARN] Stopping after {file_stats['failed']} failed input file(s); max_failed_files={max_failed_files}.")
                break
    print(f"[INFO] Input files processed: {file_stats['processed']}/{file_stats['total']} (failed={file_stats['failed']})")


def worker_order(config, path, output):
    filter_names, trigger_family = configured_filters_and_triggers(config)
    counts = {name: 0 for name in filter_names}
    baseline_total = 0
    any_fail_total = 0
    for payload, _present_filters in iter_payloads_for_file(config, path, filter_names, trigger_family):
        baseline_total += int(np.count_nonzero(payload["baseline"]))
        any_fail_total += int(np.count_nonzero(payload["any_fail"]))
        for name, failed in payload["filter_fail"].items():
            counts[name] += int(np.count_nonzero(failed))
    write_json(output, {"ok": True, "path": path, "baseline_events": baseline_total, "any_filter_fail_events": any_fail_total, "filter_counts": counts})


def worker_plot(config, path, output):
    ownership = json.load(open(config["ownership_config"]))
    order = ownership["ownership_order"]
    filter_names, trigger_family = configured_filters_and_triggers(config)
    variables = config["variables"]
    result = {
        "ok": True,
        "path": path,
        "pass_all_filter_events": 0,
        "any_filter_fail_events": 0,
        "assigned_counts": {name: 0 for name in order},
        "variables": {
            var["name"]: {
                "total": [0.0] * int(var["nbins"]),
                "components": {name: [0.0] * int(var["nbins"]) for name in order},
            }
            for var in variables
        },
    }
    for payload, _present_filters in iter_payloads_for_file(config, path, filter_names, trigger_family):
        any_fail = payload["any_fail"]
        pass_all = payload["pass_all_filters"]
        result["pass_all_filter_events"] += int(np.count_nonzero(pass_all))
        result["any_filter_fail_events"] += int(np.count_nonzero(any_fail))
        assigned = np.zeros(len(any_fail), dtype=bool)
        masks = {}
        for name in order:
            failed = payload["filter_fail"].get(name, np.zeros(len(any_fail), dtype=bool))
            claim = failed & any_fail & ~assigned
            masks[name] = claim
            assigned |= claim
            result["assigned_counts"][name] += int(np.count_nonzero(claim))
        for var in variables:
            var_name = var["name"]
            values = payload["variables"].get(var.get("expr", var_name))
            if values is None:
                continue
            counts, _errors, _edges = hist_counts(values, pass_all, var)
            result["variables"][var_name]["total"] = (np.asarray(result["variables"][var_name]["total"]) + counts).tolist()
            for name in order:
                comp_counts, _comp_errors, _ = hist_counts(values, masks[name], var)
                result["variables"][var_name]["components"][name] = (
                    np.asarray(result["variables"][var_name]["components"][name]) + comp_counts
                ).tolist()
    write_json(output, result)


def run_file_worker(config, mode, path, index):
    timeout = int(config.get("subprocess_file_timeout", config.get("timeout", 300)))
    tmp_dir = Path(config.get("worker_tmp_dir", "tmp_codex/met_filter_workers"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    output = tmp_dir / f"{mode}_{index:05d}.json"
    if output.exists():
        output.unlink()
    cleanup_stale_stage_files(config)
    cmd = [
        sys.executable,
        __file__,
        "--config",
        config["_config_path"],
        "--workerMode",
        mode,
        "--workerFile",
        path,
        "--workerOutput",
        str(output),
    ]
    print(f"[INFO] {mode} worker {index + 1}: starting {path}", flush=True)
    subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=timeout, check=True)
    with open(output) as fp:
        result = json.load(fp)
    print(f"[INFO] {mode} worker {index + 1}: done", flush=True)
    return result


def cleanup_stale_stage_files(config):
    stage_dir = Path(config.get("stage_dir", ""))
    if not stage_dir or not stage_dir.is_dir():
        return
    for path in stage_dir.glob("*_*.root"):
        pid_text = path.name.split("_", 1)[0]
        try:
            pid = int(pid_text)
        except ValueError:
            pid = None
        if pid is not None:
            try:
                os.kill(pid, 0)
                continue
            except ProcessLookupError:
                pass
            except PermissionError:
                continue
        try:
            path.unlink()
            print(f"[INFO] Removed stale staged file {path}")
        except Exception as exc:
            print(f"[WARN] Could not remove stale staged file {path}: {exc}")


def should_use_subprocess_workers(config):
    return int(config.get("subprocess_file_timeout", 0) or 0) > 0 and not config.get("_in_worker", False)


def compute_order(config):
    regions = load_regions(config.get("config_dir", "configs"))
    all_filters = list(config.get("filters") or regions["event_filters"])
    counts = {name: 0 for name in all_filters}
    baseline_total = 0
    any_fail_total = 0
    worker_failures = 0
    worker_successes = 0
    if should_use_subprocess_workers(config):
        files = configured_files(config)
        for index, path in enumerate(files):
            try:
                result = run_file_worker(config, "order", path, index)
            except subprocess.TimeoutExpired:
                worker_failures += 1
                print(f"[WARN] order worker timed out after {config.get('subprocess_file_timeout')}s: {path}")
            except subprocess.CalledProcessError as exc:
                worker_failures += 1
                print(f"[WARN] order worker failed for {path}: {exc.stderr.strip()[:500]}")
            else:
                worker_successes += 1
                baseline_total += int(result.get("baseline_events", 0))
                any_fail_total += int(result.get("any_filter_fail_events", 0))
                for name, value in result.get("filter_counts", {}).items():
                    counts[name] = counts.get(name, 0) + int(value)
                print(
                    f"[INFO] order progress {index + 1}/{len(files)}: "
                    f"baseline={baseline_total}, any_fail={any_fail_total}",
                    flush=True,
                )
            if int(config.get("max_failed_files", 0) or 0) > 0 and worker_failures >= int(config.get("max_failed_files", 0)):
                print(f"[WARN] Stopping order pass after {worker_failures} failed file worker(s).")
                break
        print(f"[INFO] Order worker successes/failures: {worker_successes}/{worker_failures}")
        if worker_successes == 0 and worker_failures > 0:
            raise RuntimeError("All raw-file order workers failed or timed out; not overwriting the ownership config.")
    else:
        for payload, _present_filters in iter_payloads(config):
            baseline_total += int(np.count_nonzero(payload["baseline"]))
            any_fail_total += int(np.count_nonzero(payload["any_fail"]))
            for name, failed in payload["filter_fail"].items():
                counts[name] += int(np.count_nonzero(failed))

    ordered = sorted([name for name, count in counts.items() if count > 0], key=lambda name: (counts[name], name))
    summary = {
        "created_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "priority_rule": "rarest inclusive filter-fail count claims multi-fail events first",
        "baseline_events": baseline_total,
        "any_filter_fail_events": any_fail_total,
        "worker_successes": worker_successes,
        "worker_failures": worker_failures,
        "filter_counts": [
            {"name": name, "label": filter_label(name), "inclusive_fail": int(counts[name])}
            for name in sorted(counts, key=lambda n: (counts[n], n))
        ],
        "ownership_order": ordered,
    }
    write_json(config["ownership_config"], summary)
    print(f"[DONE] Wrote filter ownership order to {config['ownership_config']}")
    for item in summary["filter_counts"]:
        print(f"  {item['name']:<45} {item['inclusive_fail']}")
    return summary


def make_hist(name, title, counts, errors, edges, color=None, fill=True):
    hist = ROOT.TH1D(name, "", len(edges) - 1, array("d", [float(edge) for edge in edges]))
    hist.Sumw2()
    for ibin, (value, error) in enumerate(zip(counts, errors), start=1):
        hist.SetBinContent(ibin, float(value))
        hist.SetBinError(ibin, float(error))
    hist.SetDirectory(0)
    hist.SetTitle("")
    if color is not None:
        hist.SetLineColor(color)
        if fill:
            hist.SetFillColor(color)
            hist.SetFillStyle(1001)
    return hist


def hist_counts(values, mask, variable):
    arr = np.asarray(values, dtype=float)[mask]
    arr = arr[np.isfinite(arr)]
    nbins = int(variable["nbins"])
    xmin = float(variable["xmin"])
    xmax = float(variable["xmax"])
    edges = np.linspace(xmin, xmax, nbins + 1)
    counts, _ = np.histogram(arr, bins=edges)
    if arr.size:
        counts[0] += np.count_nonzero(arr < xmin)
        counts[-1] += np.count_nonzero(arr >= xmax)
    errors = np.sqrt(counts)
    return counts.astype(float), errors.astype(float), edges


def collect_histograms(config, order):
    variables = config["variables"]
    accum = {
        var["name"]: {
            "total": np.zeros(int(var["nbins"]), dtype=float),
            "components": {name: np.zeros(int(var["nbins"]), dtype=float) for name in order},
            "edges": np.linspace(float(var["xmin"]), float(var["xmax"]), int(var["nbins"]) + 1),
        }
        for var in variables
    }
    assigned_counts = {name: 0 for name in order}
    pass_all_events = 0
    any_fail_events = 0

    if should_use_subprocess_workers(config):
        failed_files = 0
        for index, path in enumerate(configured_files(config)):
            try:
                result = run_file_worker(config, "plot", path, index)
            except subprocess.TimeoutExpired:
                failed_files += 1
                print(f"[WARN] plot worker timed out after {config.get('subprocess_file_timeout')}s: {path}")
            except subprocess.CalledProcessError as exc:
                failed_files += 1
                print(f"[WARN] plot worker failed for {path}: {exc.stderr.strip()[:500]}")
            else:
                pass_all_events += int(result.get("pass_all_filter_events", result.get("total_events", 0)))
                any_fail_events += int(result.get("any_filter_fail_events", 0))
                for name, value in result.get("assigned_counts", {}).items():
                    assigned_counts[name] = assigned_counts.get(name, 0) + int(value)
                for var in variables:
                    var_name = var["name"]
                    block = result.get("variables", {}).get(var_name, {})
                    accum[var_name]["total"] += np.asarray(block.get("total", []), dtype=float)
                    for name in order:
                        accum[var_name]["components"][name] += np.asarray(block.get("components", {}).get(name, []), dtype=float)
            if int(config.get("max_failed_files", 0) or 0) > 0 and failed_files >= int(config.get("max_failed_files", 0)):
                print(f"[WARN] Stopping plot pass after {failed_files} failed file worker(s).")
                break
        print(f"[INFO] Plot worker failures: {failed_files}")
    else:
        for payload, _present_filters in iter_payloads(config):
            any_fail = payload["any_fail"]
            pass_all = payload["pass_all_filters"]
            pass_all_events += int(np.count_nonzero(pass_all))
            any_fail_events += int(np.count_nonzero(any_fail))
            assigned = np.zeros(len(any_fail), dtype=bool)
            masks = {}
            for name in order:
                failed = payload["filter_fail"].get(name, np.zeros(len(any_fail), dtype=bool))
                claim = failed & any_fail & ~assigned
                masks[name] = claim
                assigned |= claim
                assigned_counts[name] += int(np.count_nonzero(claim))

            for var in variables:
                var_name = var["name"]
                values = payload["variables"].get(var.get("expr", var_name))
                if values is None:
                    continue
                counts, _errors, edges = hist_counts(values, pass_all, var)
                accum[var_name]["total"] += counts
                accum[var_name]["edges"] = edges
                for name in order:
                    comp_counts, _comp_errors, _ = hist_counts(values, masks[name], var)
                    accum[var_name]["components"][name] += comp_counts

    return accum, assigned_counts, pass_all_events, any_fail_events


def hist_cache_path(config):
    return Path(config.get("hist_cache", Path(config.get("worker_tmp_dir", "tmp_codex/met_filter_workers")) / "met_filter_hist_cache.json"))


def pack_hist_payloads(hist_payloads):
    return {
        var_name: {
            "total": payload["total"].tolist(),
            "edges": payload["edges"].tolist(),
            "components": {name: counts.tolist() for name, counts in payload["components"].items()},
        }
        for var_name, payload in hist_payloads.items()
    }


def unpack_hist_payloads(payload):
    return {
        var_name: {
            "total": np.asarray(block["total"], dtype=float),
            "edges": np.asarray(block["edges"], dtype=float),
            "components": {name: np.asarray(counts, dtype=float) for name, counts in block.get("components", {}).items()},
        }
        for var_name, block in payload.items()
    }


def write_hist_cache(config, order, hist_payloads, assigned_counts, pass_all_events, any_fail_events):
    cache = {
        "created_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "input_filelist": config.get("input_filelist"),
        "ownership_config": config.get("ownership_config"),
        "order": order,
        "assigned_counts": assigned_counts,
        "pass_all_filter_events": pass_all_events,
        "any_filter_fail_events": any_fail_events,
        "variables": pack_hist_payloads(hist_payloads),
    }
    path = hist_cache_path(config)
    write_json(path, cache)
    print(f"[DONE] Wrote redraw histogram cache to {path}")


def load_hist_cache(config):
    path = hist_cache_path(config)
    with open(path) as fp:
        cache = json.load(fp)
    return (
        cache.get("order", []),
        unpack_hist_payloads(cache["variables"]),
        {name: int(value) for name, value in cache.get("assigned_counts", {}).items()},
        int(cache.get("pass_all_filter_events", 0)),
        int(cache.get("any_filter_fail_events", 0)),
    )


def combine_worker_hist_cache(config, order):
    variables = config["variables"]
    tmp_dir = Path(config.get("worker_tmp_dir", "tmp_codex/met_filter_workers"))
    worker_paths = sorted(tmp_dir.glob("plot_*.json"))
    if not worker_paths:
        raise RuntimeError(f"No plot worker JSON files found under {tmp_dir}; run the plot step once before redraw.")

    accum = {
        var["name"]: {
            "total": np.zeros(int(var["nbins"]), dtype=float),
            "components": {name: np.zeros(int(var["nbins"]), dtype=float) for name in order},
            "edges": np.linspace(float(var["xmin"]), float(var["xmax"]), int(var["nbins"]) + 1),
        }
        for var in variables
    }
    assigned_counts = {name: 0 for name in order}
    pass_all_events = 0
    any_fail_events = 0
    used = 0
    for path in worker_paths:
        with open(path) as fp:
            result = json.load(fp)
        if not result.get("ok", False):
            continue
        used += 1
        pass_all_events += int(result.get("pass_all_filter_events", result.get("total_events", 0)))
        any_fail_events += int(result.get("any_filter_fail_events", 0))
        for name, value in result.get("assigned_counts", {}).items():
            assigned_counts[name] = assigned_counts.get(name, 0) + int(value)
        for var in variables:
            var_name = var["name"]
            block = result.get("variables", {}).get(var_name, {})
            accum[var_name]["total"] += np.asarray(block.get("total", []), dtype=float)
            for name in order:
                accum[var_name]["components"][name] += np.asarray(block.get("components", {}).get(name, []), dtype=float)
    print(f"[INFO] Built redraw cache from {used}/{len(worker_paths)} worker JSON file(s).")
    return accum, assigned_counts, pass_all_events, any_fail_events


def add_cms_labels(style, era, lumi_fb, cms_label, lumi_label=None, energy_label=None):
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(61)
    latex.SetTextSize(style["cms_text_size"])
    latex.DrawLatex(0.18, 0.82, "CMS")
    if cms_label:
        latex.SetTextFont(52)
        latex.SetTextSize(style["cms_text_size"] * 0.92)
        latex.DrawLatex(0.305, 0.82, cms_label)
    latex.SetTextFont(42)
    latex.SetTextSize(style["lumi_text_size"])
    label = lumi_label or f"{lumi_fb:.1f} fb^{{-1}}"
    energy = energy_label or "13.6 TeV"
    latex.SetTextAlign(11)
    latex.DrawLatex(0.16, 0.910, label)
    latex.SetTextAlign(31)
    latex.DrawLatex(0.955, 0.910, energy)
    return latex


def scaled_pass_all_to_fail_stack(pass_all_counts, fail_stack_counts, normalize=True):
    raw_integral = float(np.sum(pass_all_counts))
    fail_integral = float(np.sum(fail_stack_counts))
    scale = 1.0
    if normalize and raw_integral > 0.0 and fail_integral > 0.0:
        scale = fail_integral / raw_integral
    scaled = pass_all_counts * scale
    errors = np.sqrt(pass_all_counts) * scale
    return scaled, errors, scale, raw_integral, fail_integral


def occupancy_score(counts, edges, side, ymin, ymax, logy):
    if counts.size == 0 or ymax <= ymin:
        return 0.0
    centers = 0.5 * (edges[:-1] + edges[1:])
    split = 0.5 * (edges[0] + edges[-1])
    if side == "left":
        region = centers < split
    else:
        region = centers >= split
    if not np.any(region):
        return 0.0
    peak = float(np.max(counts[region]))
    if peak <= 0.0:
        return 0.0
    if logy:
        peak = max(peak, ymin)
        return (math.log10(peak) - math.log10(ymin)) / max(math.log10(ymax) - math.log10(ymin), 1e-6)
    return peak / ymax


def make_two_row_component_legend(legend_entries, edges, data_counts, stack_total, ymin, ymax, logy):
    n_entries = len(legend_entries)
    ncols = max(1, int(math.ceil(n_entries / 2.0)))
    legend = ROOT.TLegend(0.20, 0.665, 0.95, 0.780)
    legend.SetBorderSize(0)
    legend.SetFillStyle(1001)
    legend.SetFillColor(ROOT.kWhite)
    legend.SetNColumns(ncols)
    legend.SetColumnSeparation(0.030)
    legend.SetEntrySeparation(0.010)
    legend.SetMargin(0.10)
    legend.SetTextSize(max(0.027, min(0.038, 0.18 / max(ncols, 1))))
    return legend


def draw_variable(config, variable, payload, order, assigned_counts, pass_all_events, any_fail_events, output_dir):
    style = {
        "cms_text_size": 0.070,
        "lumi_text_size": 0.052,
        "axis_title_size": 0.070,
        "axis_label_size": 0.060,
        "axis_title_offset": 0.92,
        "legend_text_size": 0.043,
        "data_marker_size": 1.85,
    }
    edges = payload["edges"]
    raw_pass_all = payload["total"]
    stack_total = np.zeros_like(raw_pass_all)
    for counts in payload["components"].values():
        stack_total += counts
    data_counts, data_errors, data_scale, raw_data_integral, fail_stack_integral = scaled_pass_all_to_fail_stack(
        raw_pass_all,
        stack_total,
        bool(config.get("normalize_pass_all_to_fail_stack", True)),
    )
    data_hist = make_hist(
        f"h_data_{variable['name']}", "", data_counts, data_errors, edges,
        color=ROOT.kBlack, fill=False,
    )
    data_hist.SetMarkerStyle(20)
    data_hist.SetMarkerSize(style["data_marker_size"] * 1.08)
    data_hist.SetLineColor(ROOT.kBlack)
    data_hist.SetTitle("")

    stack = ROOT.THStack(f"stack_{variable['name']}", "")
    keep = [data_hist, stack]
    legend_entries = []
    stack_order = sorted(order, key=lambda name: assigned_counts.get(name, 0))
    colors = {name: root_color(PALETTE[i % len(PALETTE)]) for i, name in enumerate(stack_order)}
    for name in stack_order:
        counts = payload["components"].get(name)
        if counts is None or float(np.sum(counts)) <= 0:
            continue
        hist = make_hist(f"h_{name}_{variable['name']}", "", counts, np.sqrt(counts), edges, colors[name])
        stack.Add(hist)
        keep.append(hist)
        legend_entries.append((hist, filter_label(name), int(np.sum(counts))))

    canvas = ROOT.TCanvas(f"c_{variable['name']}", "", 900, 760)
    canvas.SetMargin(0.16, 0.045, 0.17, 0.105)
    canvas.SetTicks(1, 1)
    if bool(config.get("force_logy", False) or variable.get("logy", config.get("default_logy", True))):
        canvas.SetLogy(True)
    canvas.cd()

    ymax = max(
        float(np.max(data_counts)) if data_counts.size else 0.0,
        float(np.max(stack_total)) if stack_total.size else 0.0,
        1.0,
    )
    if canvas.GetLogy():
        ymin = max(0.5, float(variable.get("ymin", 0.5)))
        ymax_plot = max(10.0, ymax * float(variable.get("ymax_scale", 80.0)))
        stack.SetMinimum(ymin)
        stack.SetMaximum(ymax_plot)
    else:
        ymin = 0.0
        ymax_plot = max(1.0, ymax * float(variable.get("ymax_scale", 1.55)))
        stack.SetMinimum(0.0)
        stack.SetMaximum(ymax_plot)
    stack.Draw("HIST")
    stack.GetXaxis().SetTitle(variable.get("title", variable["name"]))
    stack.GetYaxis().SetTitle("Events")
    stack.GetXaxis().SetTitleSize(style["axis_title_size"])
    stack.GetYaxis().SetTitleSize(style["axis_title_size"])
    stack.GetXaxis().SetLabelSize(style["axis_label_size"])
    stack.GetYaxis().SetLabelSize(style["axis_label_size"])
    stack.GetXaxis().SetTitleOffset(1.02)
    stack.GetYaxis().SetTitleOffset(style["axis_title_offset"])
    data_hist.Draw("E1 X0 SAME")

    data_legend = ROOT.TLegend(0.55, 0.790, 0.95, 0.850)
    data_legend.SetBorderSize(0)
    data_legend.SetFillStyle(1001)
    data_legend.SetFillColor(ROOT.kWhite)
    data_legend.SetTextSize(0.040)
    data_legend.SetMargin(0.12)
    if bool(config.get("normalize_pass_all_to_fail_stack", True)) and data_scale != 1.0:
        data_legend.AddEntry(data_hist, f"Pass all, norm. ({int(raw_data_integral)})", "lep")
    else:
        data_legend.AddEntry(data_hist, f"Pass all ({int(raw_data_integral)})", "lep")
    data_legend.Draw()

    comp_legend = make_two_row_component_legend(legend_entries, edges, data_counts, stack_total, ymin, ymax_plot, canvas.GetLogy())
    for hist, label, _count in reversed(legend_entries):
        comp_legend.AddEntry(hist, label, "f")
    comp_legend.Draw()

    keep.extend([
        data_legend,
        comp_legend,
        add_cms_labels(
            style,
            config["era"],
            float(config.get("lumi_fb", 0.0)),
            config.get("cms_label", "Preliminary"),
            config.get("lumi_label"),
            config.get("energy_label", "13.6 TeV"),
        ),
    ])
    output_dir.mkdir(parents=True, exist_ok=True)
    out = output_dir / f"{variable['name']}.png"
    canvas.SaveAs(str(out))
    return out, keep


def draw_filter_summary(config, order, ownership, assigned_counts, output_dir):
    rows = ownership.get("filter_counts", [])
    labels = [row["name"] for row in rows if row["inclusive_fail"] > 0]
    if not labels:
        return None
    edges = np.arange(len(labels) + 1, dtype=float)
    inclusive = np.array([next(row["inclusive_fail"] for row in rows if row["name"] == name) for name in labels], dtype=float)
    assigned = np.array([assigned_counts.get(name, 0) for name in labels], dtype=float)
    h_inc = make_hist("h_filter_inclusive", "", inclusive, np.sqrt(inclusive), edges, ROOT.kBlack, fill=False)
    h_assigned = make_hist("h_filter_assigned", "", assigned, np.sqrt(assigned), edges, root_color("#5790FC"))
    for ibin, name in enumerate(labels, start=1):
        h_assigned.GetXaxis().SetBinLabel(ibin, filter_label(name))
        h_inc.GetXaxis().SetBinLabel(ibin, filter_label(name))
    h_inc.SetMarkerStyle(20)
    h_inc.SetMarkerSize(1.6)

    canvas = ROOT.TCanvas("c_filter_fail_summary", "", 1100, 760)
    canvas.SetMargin(0.16, 0.045, 0.30, 0.105)
    canvas.SetTicks(1, 1)
    canvas.SetLogy(True)
    h_assigned.SetMinimum(0.5)
    h_assigned.SetMaximum(max(10.0, float(np.max(inclusive)) * 60.0))
    h_assigned.GetYaxis().SetTitle("Events")
    h_assigned.GetXaxis().SetLabelSize(0.045)
    h_assigned.GetYaxis().SetLabelSize(0.060)
    h_assigned.GetYaxis().SetTitleSize(0.070)
    h_assigned.GetYaxis().SetTitleOffset(0.92)
    h_assigned.LabelsOption("v", "X")
    h_assigned.Draw("HIST")
    h_inc.Draw("E1 X0 SAME")
    legend = ROOT.TLegend(0.52, 0.70, 0.95, 0.84)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.048)
    legend.AddEntry(h_assigned, "Exclusive rarest-filter ownership", "f")
    legend.AddEntry(h_inc, "Inclusive failed-filter count", "lep")
    legend.Draw()
    add_cms_labels(
        {"cms_text_size": 0.070, "lumi_text_size": 0.052},
        config["era"],
        float(config.get("lumi_fb", 0.0)),
        config.get("cms_label", "Preliminary"),
        config.get("lumi_label"),
        config.get("energy_label", "13.6 TeV"),
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    out = output_dir / "filter_fail_summary.png"
    canvas.SaveAs(str(out))
    return out


def render_plots(config, ownership, order, hist_payloads, assigned_counts, pass_all_events, any_fail_events):
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    written = []
    keep = []
    summary = draw_filter_summary(config, order, ownership, assigned_counts, output_dir)
    if summary:
        written.append(summary)
    for variable in config["variables"]:
        path, objects = draw_variable(
            config,
            variable,
            hist_payloads[variable["name"]],
            order,
            assigned_counts,
            pass_all_events,
            any_fail_events,
            output_dir,
        )
        written.append(path)
        keep.extend(objects)
    write_json(
        output_dir / "met_filter_failure_manifest.json",
        {
            "created_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "input_filelist": config["input_filelist"],
            "ownership_config": config["ownership_config"],
            "hist_cache": str(hist_cache_path(config)),
            "pass_all_filter_events": pass_all_events,
            "any_filter_fail_events": any_fail_events,
            "assigned_counts": assigned_counts,
            "estimated_lumi_fb": config.get("estimated_lumi_fb"),
            "input_file_fraction": config.get("input_file_fraction"),
            "plots": [str(path) for path in written],
        },
    )
    print(f"[DONE] Wrote {len(written)} plot(s) to {output_dir}")


def load_ownership(config):
    ownership_path = Path(config["ownership_config"])
    if not ownership_path.exists():
        ownership = compute_order(config)
    else:
        with open(ownership_path) as fp:
            ownership = json.load(fp)
    order = ownership["ownership_order"]
    if not order:
        raise RuntimeError("No failed MET filters survived the configured selection.")
    return ownership, order


def plot(config):
    apply_lumi_estimate(config)
    ownership, order = load_ownership(config)
    hist_payloads, assigned_counts, pass_all_events, any_fail_events = collect_histograms(config, order)
    write_hist_cache(config, order, hist_payloads, assigned_counts, pass_all_events, any_fail_events)
    render_plots(config, ownership, order, hist_payloads, assigned_counts, pass_all_events, any_fail_events)


def redraw(config):
    apply_lumi_estimate(config)
    ownership, order = load_ownership(config)
    cache_path = hist_cache_path(config)
    if cache_path.exists():
        cached_order, hist_payloads, assigned_counts, pass_all_events, any_fail_events = load_hist_cache(config)
        if cached_order and cached_order != order:
            print("[WARN] Cached filter order differs from ownership config; using ownership config order for drawing.")
    else:
        hist_payloads, assigned_counts, pass_all_events, any_fail_events = combine_worker_hist_cache(config, order)
        write_hist_cache(config, order, hist_payloads, assigned_counts, pass_all_events, any_fail_events)
    render_plots(config, ownership, order, hist_payloads, assigned_counts, pass_all_events, any_fail_events)


def main():
    ap = argparse.ArgumentParser(description="Plot high-MET data events that fail configured MET filters.")
    ap.add_argument("--config", default="configs/met_filter_failures_2024.json")
    ap.add_argument("--step", choices=["all", "build-filelist", "order", "plot", "redraw"], default="all")
    ap.add_argument("--forceFilelist", action="store_true")
    ap.add_argument("--workerMode", choices=["", "order", "plot"], default="", help=argparse.SUPPRESS)
    ap.add_argument("--workerFile", default="", help=argparse.SUPPRESS)
    ap.add_argument("--workerOutput", default="", help=argparse.SUPPRESS)
    ap.add_argument("--cleanupStage", action="store_true", help="Remove staged ROOT files whose worker PID is no longer alive.")
    args = ap.parse_args()

    config = load_config(args.config)
    if args.cleanupStage:
        cleanup_stale_stage_files(config)
        return

    if args.workerMode:
        config["_in_worker"] = True
        if args.workerMode == "order":
            worker_order(config, args.workerFile, args.workerOutput)
        elif args.workerMode == "plot":
            worker_plot(config, args.workerFile, args.workerOutput)
        return

    if args.step in ("all", "build-filelist"):
        build_filelist(config, force=args.forceFilelist)
    if args.step in ("all", "order"):
        compute_order(config)
    if args.step in ("all", "plot"):
        plot(config)
    if args.step == "redraw":
        redraw(config)


if __name__ == "__main__":
    main()

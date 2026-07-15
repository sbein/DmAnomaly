import numpy as np
import os
import re
import shutil
import subprocess
import awkward as ak

FLAT_TREE_CANDIDATES = ("tEvent", "Events")
# =========================
# DAS access
# =========================

def das_list_files(dataset, instance="prod/global"):
    """
    Returns list of /store/... files (not prefixed with redirector).
    """
    cmd = [dasgoclient_executable(), "-query", f"file dataset={dataset} instance={instance}"]
    out = subprocess.check_output(cmd, text=True, env=external_tool_env())
    files = [line.strip() for line in out.splitlines() if line.strip().startswith("/store/")]
    if not files:
        raise RuntimeError(f"DAS returned no /store files for {dataset}; raw output was: {out!r}")
    return files


def external_tool_env():
    """
    Keep LCG Python for this process, but do not leak PYTHONHOME/PYTHONPATH into
    external CMS shell wrappers that may invoke system /usr/bin/python3.
    """
    env = os.environ.copy()
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    return env


def dasgoclient_executable():
    """Prefer PATH, then fall back to the canonical CMS wrapper on CVMFS."""
    found = shutil.which("dasgoclient")
    if found:
        return found
    fallback = "/cvmfs/cms.cern.ch/common/dasgoclient"
    if os.path.exists(fallback):
        return fallback
    raise FileNotFoundError("Could not find dasgoclient on PATH or at /cvmfs/cms.cern.ch/common/dasgoclient")


def infer_year_primary_from_das(das_dataset: str):
    # "/PRIMARY/CAMPAIGN/TIER"
    toks = das_dataset.strip("/").split("/")
    if len(toks) < 3:
        return None, None
    primary = toks[0]
    campaign = toks[1]
    m = re.search(r"RunIII(\d{4})", campaign)
    year = m.group(1) if m else None
    return year, primary

def lookup_xsec_from_samples(year: str, primary: str):
    # assumes samples.py is importable (tools/ is on PYTHONPATH when running from repo root)
    from samples import xsec_pb
    return float(xsec_pb[year][primary])


def get_flat_tree(root_file, preferred=None):
    """
    Return (tree_name, tree) for pilot or production flat ntuples.
    Prefer an explicitly requested tree if present, then fall back to known names.
    """
    candidates = []
    if preferred:
        candidates.append(preferred)
    candidates.extend(name for name in FLAT_TREE_CANDIDATES if name not in candidates)
    for name in candidates:
        if name in root_file:
            return name, root_file[name]
    raise KeyError(f"Could not find a flat event tree; tried {candidates}")
    

# =========================
# Utilities
# =========================

def wrap_to_pi(x):
    return ((x + np.pi) % (2 * np.pi)) - np.pi

def delta_r(eta1, phi1, eta2, phi2):
    dphi = wrap_to_pi(phi1 - phi2)
    deta = eta1 - eta2
    return np.sqrt(deta * deta + dphi * dphi)

def pt_eta_phi_m_to_pxpypze(pt, eta, phi, mass):
    px = pt * np.cos(phi)
    py = pt * np.sin(phi)
    pz = pt * np.sinh(eta)
    e  = np.sqrt(px*px + py*py + pz*pz + mass*mass)
    return px, py, pz, e



def compute_genZpt(gen_pdgId, gen_pt, gen_statusFlags):
    """
    Z boson pT (pdgId=23), prefer isLastCopy bit 13.
    Returns numpy float32 per event. If none, 0.
    """
    isZ = (gen_pdgId == 23)
    isLastCopy = ((gen_statusFlags & (1 << 13)) != 0)
    mask_last = isZ & isLastCopy

    pt_last = ak.where(mask_last, gen_pt, -1.0)
    best_last = ak.max(pt_last, axis=1, initial=-1.0)

    pt_any = ak.where(isZ, gen_pt, -1.0)
    best_any = ak.max(pt_any, axis=1, initial=-1.0)

    best = ak.where(best_last > 0, best_last, best_any)
    best = ak.where(best > 0, best, 0.0)
    return np.asarray(best, dtype="float32")

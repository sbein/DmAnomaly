#!/usr/bin/env python3
# tools/refineSimulationToData.py

import argparse
import json
import os
import glob
from pathlib import Path
from array import array


import numpy as np
import uproot
import awkward as ak

import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset

from sklearn.preprocessing import QuantileTransformer

import ROOT
ROOT.gStyle.SetOptStat(0)

from utils import get_flat_tree

# =========================
# User config
# =========================

'''
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
'''

# ---- Input DY control region samples
# "Data" for DCTR training: FullSim Z->ll (cleaned DY proxy) *scored*
DATA_FULLSIM_GLOB = "skims/bkgproxy_mumu_scored.root"

# "MC" for DCTR training: FastSim Z->ll (treated as MC) *scored*
MC_FASTSIM_GLOB   = "skims/bkgproxy_mumu_mc_scored.root"

# Tree name
TREE_NAME = "Events"

# Output dirs
PLOTS_DIR  = Path("plots_dctr")
MODELS_DIR = Path("models")
PLOTS_DIR.mkdir(parents=True, exist_ok=True)
MODELS_DIR.mkdir(parents=True, exist_ok=True)

# Training
EPOCHS = 2000
BATCH_SIZE = 2048
LR = 2e-4
WEIGHT_CLIP = (0.0, 50.0)  # clip weights to avoid insane tails; tune as desired
SEED = 12345

# Calibration bins
CALIB_NBINS = 20

GENERAL_NBINS = 20

'''
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
'''

# -------------------------
# Training inputs: use everything except run/lumi/event/nJet/isTrain (and exclude isSignal by default)
# -------------------------
BASE_TRAIN_FEATURES = ["nJetSelected", "Jet2_pt", "Jet3_pt", "ptmiss", "HT", "Jet4_pt", "Jet1_pt","Jet3_dphi", "Jet2_dphi", "Jet4_eta", "Jet2_eta", "Jet1_dphi", "Jet4_dphi", "Jet3_eta", "Jet1_eta"]

MASK_FEATURES = ["anomalyScore"]
TRAIN_FEATURES = BASE_TRAIN_FEATURES

# Variables to plot (include dctr_C later)
PLOT_VARS = BASE_TRAIN_FEATURES[:] + ["anomalyScore"]
EXTRA_PLOT_VARS = ["dctr_C","dctr_w"]


# -------------------------
# Preprocessing configuration
# -------------------------
PT_FEATURES = {
    "ptmiss", "HT", "genZpt",
    "Jet1_pt", "Jet2_pt", "Jet3_pt", "Jet4_pt",
}

MASK_FEATURES_SET = set(MASK_FEATURES)
DISCRETE_FEATURES = {"nJetSelected"}  # keep raw


def load_runtime_config(path):
    cfg = {
        "data_files": DATA_FULLSIM_GLOB,
        "mc_files": MC_FASTSIM_GLOB,
        "tree_name": TREE_NAME,
        "plots_dir": str(PLOTS_DIR),
        "models_dir": str(MODELS_DIR),
        "epochs": EPOCHS,
        "batch_size": BATCH_SIZE,
        "learning_rate": LR,
        "weight_clip": list(WEIGHT_CLIP),
        "seed": SEED,
        "calibration_nbins": CALIB_NBINS,
        "features": BASE_TRAIN_FEATURES,
        "plot_vars": PLOT_VARS,
        "extra_plot_vars": EXTRA_PLOT_VARS
    }
    if path:
        with open(path) as fp:
            cfg.update(json.load(fp))
    return cfg

# =========================
# Helpers
# =========================

def expand_files(pattern_or_glob: str):
    files = sorted(glob.glob(pattern_or_glob))
    if not files and os.path.exists(pattern_or_glob):
        files = [pattern_or_glob]
    return files


def safe_get_branch(tree, name):
    # uproot: tree.keys() yields bytes/strings depending; handle robustly
    try:
        return name in tree.keys()
    except Exception:
        keys = [k.decode() if isinstance(k, bytes) else k for k in tree.keys()]
        return name in keys


def load_branches_as_numpy(files, branches, tree_name=TREE_NAME, max_events=None):
    """
    Load specified branches from multiple ROOT files into a dict of numpy arrays.
    Missing branches are filled with zeros.
    """
    out = {b: [] for b in branches}
    n_total = 0

    for fpath in files:
        with uproot.open(fpath) as f:
            _, tree = get_flat_tree(f, preferred=tree_name)
            present = []
            missing = []
            for b in branches:
                if safe_get_branch(tree, b):
                    present.append(b)
                else:
                    missing.append(b)

            arrs = tree.arrays(present, library="ak")
            n = len(arrs[present[0]]) if present else len(tree)

            # Convert present branches
            for b in present:
                out[b].append(np.asarray(arrs[b]))

            # Fill missing with zeros
            for b in missing:
                out[b].append(np.zeros(n, dtype="float32"))

        n_total += n
        if max_events is not None and n_total >= max_events:
            break

    # concatenate
    final = {}
    for b in branches:
        if len(out[b]) == 0:
            final[b] = np.zeros(0, dtype="float32")
        else:
            final[b] = np.concatenate(out[b], axis=0)
            # enforce float32 except for integer-like branches
            if b in ["nJetSelected"]:
                final[b] = final[b].astype("int32", copy=False)
            else:
                final[b] = final[b].astype("float32", copy=False)

    return final


def stack_features(dct, feature_list):
    # Determine n from any present branch array
    n = None
    for v in dct.values():
        if hasattr(v, "shape") and len(v.shape) >= 1 and v.shape[0] > 0:
            n = v.shape[0]
            break
    if n is None:
        n = 0

    cols = []
    for k in feature_list:
        # Derived masks
        if isinstance(k, str) and k.endswith("_has") and k.startswith("Jet") and k.count("_") == 1:
            pt_name = k.replace("_has", "_pt")
            pt = dct.get(pt_name, np.zeros(n, dtype="float32"))
            a = (pt > 0).astype("float32", copy=False)
        else:
            a = dct.get(k, np.zeros(n, dtype="float32"))
            a = np.asarray(a)

            if a.dtype.kind in ("i", "u"):
                a = a.astype("float32", copy=False)
            else:
                a = a.astype("float32", copy=False)

        # Force correct length
        if a.shape[0] != n:
            if a.shape[0] == 0:
                a = np.zeros(n, dtype="float32")
            else:
                a = a[:n].astype("float32", copy=False)

        cols.append(a.reshape(-1, 1))

    X = np.concatenate(cols, axis=1).astype("float32", copy=False)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    return X


class FeatureTransformer:
    """
    - log10 on pt variables (ptmiss, HT, genZpt, Jet*_pt)
    - Gaussianize other continuous variables via QuantileTransformer
    - leave discrete vars (e.g. nJetSelected) unchanged
    Handles padded zeros by:
      * log vars: keep 0 -> 0, else log10(max(x, eps))
      * gaussian vars: keep 0 -> 0, fit QT on nonzero entries only
    """
    def __init__(self, feature_names, eps=1e-6, n_quantiles=2000, random_state=42,
                 discrete_features=("nJetSelected",)):
        self.feature_names = list(feature_names)
        self.eps = eps
        self.random_state = random_state
        self.n_quantiles = n_quantiles
        self.discrete_features = set(discrete_features)

        self.log_features = [b for b in self.feature_names
                             if (b in ("ptmiss", "HT", "genZpt"))
                             or (b.startswith("Jet") and b.endswith("_pt"))]

        self.no_transform = [b for b in self.feature_names if b in self.discrete_features]

        self.gauss_features = [b for b in self.feature_names
                               if (b not in self.log_features) and (b not in self.no_transform)]

        self._name_to_idx = {n: i for i, n in enumerate(self.feature_names)}
        self._log_idx = np.array([self._name_to_idx[n] for n in self.log_features if n in self._name_to_idx], dtype=int)

        self.qt_per_feature = {}
        self._fitted = False

    def fit(self, X_train):
        # Fit QT per feature on nonzero entries only
        self.qt_per_feature = {}
        for name in self.gauss_features:
            idx = self._name_to_idx[name]
            col = X_train[:, idx].astype(np.float64, copy=False)
            mask = (col != 0.0) & np.isfinite(col)
            vals = col[mask].reshape(-1, 1)

            if vals.shape[0] < 20:
                self.qt_per_feature[name] = None
                continue

            qt = QuantileTransformer(
                n_quantiles=min(self.n_quantiles, vals.shape[0]),
                output_distribution="normal",
                subsample=int(1e9),
                random_state=self.random_state,
                copy=True,
            )
            qt.fit(vals)
            self.qt_per_feature[name] = qt

        self._fitted = True
        return self

    def transform(self, X):
        assert self._fitted, "FeatureTransformer must be fit() before transform()."
        Xt = X.astype(np.float32, copy=True)

        # log10 for pt features, keep zeros as zero
        if self._log_idx.size > 0:
            Xp = Xt[:, self._log_idx]
            nonzero = Xp > 0.0
            Xp_out = Xp.copy()
            Xp_out[nonzero] = np.log10(np.maximum(Xp[nonzero], self.eps))
            Xt[:, self._log_idx] = Xp_out

        # gaussianize non-pt continuous features, keep zeros as zero
        for name in self.gauss_features:
            qt = self.qt_per_feature.get(name, None)
            if qt is None:
                continue
            idx = self._name_to_idx[name]
            col = Xt[:, idx].astype(np.float64, copy=True)
            mask = (col != 0.0) & np.isfinite(col)
            if np.any(mask):
                col_t = col.copy()
                col_t[mask] = qt.transform(col[mask].reshape(-1, 1)).reshape(-1)
                Xt[:, idx] = col_t.astype(np.float32)

        Xt = np.nan_to_num(Xt, nan=0.0, posinf=0.0, neginf=0.0)
        return Xt





class MLP(nn.Module):
    def __init__(self, in_dim):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, 16),
            nn.ReLU(),
            nn.Linear(16, 16),
            nn.ReLU(),    
            nn.Linear(16, 1),  # logit
        )

    def forward(self, x):
        return self.net(x).squeeze(-1)


def set_seed(seed=SEED):
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def sigmoid_np(x):
    return 1.0 / (1.0 + np.exp(-x))


def ensure_root_batch():
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.SetDefaultSumw2(True)


def make_hist_from_numpy(name, title, x, w, nbins, xmin, xmax):
    h = ROOT.TH1F(name, title, nbins, xmin, xmax)
    # Fill using FillN for speed
    x_arr = array('d', x.astype('float64', copy=False))
    w_arr = array('d', w.astype('float64', copy=False))
    h.FillN(len(x_arr), x_arr, w_arr)
    return h


def infer_binning(x_data, x_mc, varname):
    """
    Reasonable defaults:
      - ints: fixed bins
      - angles: [-pi, pi]
      - otherwise: robust range from percentiles
    """
    # special handling
    if "dphi" in varname.lower():
        return 32, -np.pi, np.pi

    if varname in ("nJetSelected", "nJet"):
        # up to, say, 15 bins; you can tune
        nbins = 16
        xmin, xmax = -0.5, 15.5
        return nbins, xmin, xmax

    # continuous: percentile-based
    x = np.concatenate([x_data, x_mc], axis=0)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return 20, 0.0, 1.0

    lo = np.percentile(x, 0.5)
    hi = np.percentile(x, 99.5)
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        lo, hi = float(np.min(x)), float(np.max(x))
        if hi <= lo:
            hi = lo + 1.0

    # pad a little
    pad = 0.05 * (hi - lo)
    return 20, float(lo - pad), float(hi + pad)


def style_hist(h, color, marker_style=20, line_width=2):
    h.SetLineColor(color)
    h.SetMarkerColor(color)
    h.SetMarkerStyle(marker_style)
    h.SetLineWidth(line_width)


def make_ratio_canvas(varname, h_data, h_mc, h_mcw, persist_list, out_png):
    """
    Upper: data, mc, weighted-mc
    Lower: (mc/data) and (wmc/data)
    Also does shape normalization of mc and wmc to data yield (incl under/overflow).
    """
    c = ROOT.TCanvas(f"c_{varname}", varname, 900, 900)
    persist_list.append(c)

    p1 = ROOT.TPad("p1", "p1", 0.0, 0.30, 1.0, 1.0)
    p2 = ROOT.TPad("p2", "p2", 0.0, 0.00, 1.0, 0.30)
    persist_list += [p1, p2]

    p1.SetBottomMargin(0.12)  # <- key: show x-axis labels on upper pad
    p1.SetTopMargin(0.07)
    p1.SetLeftMargin(0.12)
    p1.SetRightMargin(0.04)

    p2.SetTopMargin(0.03)
    p2.SetBottomMargin(0.35)
    p2.SetLeftMargin(0.12)
    p2.SetRightMargin(0.04)

    p1.Draw()
    p2.Draw()

    # --- shape normalize MC and weighted MC to Data yield (incl under/overflow)
    iD = h_data.Integral(0, h_data.GetNbinsX() + 1)
    iM = h_mc.Integral(0, h_mc.GetNbinsX() + 1)
    iW = h_mcw.Integral(0, h_mcw.GetNbinsX() + 1)
    if iM > 0:
        h_mc.Scale(iD / iM)
    if iW > 0:
        h_mcw.Scale(iD / iW)

    # Upper
    p1.cd()
    p1.SetLogy()

    maxy = max(h_data.GetMaximum(), h_mc.GetMaximum(), h_mcw.GetMaximum())
    h_data.SetMaximum(1.35 * maxy)

    h_data.SetTitle("")
    h_data.GetYaxis().SetTitle("Events (shape norm.)")
    h_data.GetYaxis().SetTitleSize(0.05)
    h_data.GetYaxis().SetTitleOffset(0.85)
    h_data.GetYaxis().SetLabelSize(0.045)
    h_data.GetXaxis().SetLabelSize(0.045)
    h_data.GetXaxis().SetTitleSize(0.05)
    h_data.GetXaxis().SetTitle(varname)

    h_data.GetYaxis().SetRangeUser(0.1,5*h_data.GetMaximum())
    h_data.Draw("E1")
    h_mc.Draw("HIST SAME")
    h_mcw.Draw("HIST SAME")
    h_data.Draw("E1 SAME")  # redraw points on top

    leg = ROOT.TLegend(0.65, 0.72, 0.97, 0.92)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    leg.AddEntry(h_data, '"Data" (FullSim DY)', "lep")
    leg.AddEntry(h_mc,   '"MC" (FastSim DY)',   "l")
    leg.AddEntry(h_mcw,  'Weighted "MC"',       "l")
    leg.Draw()
    persist_list.append(leg)

    # Lower ratios
    p2.cd()

    r_mc  = h_mc.Clone(f"r_mc_{varname}")
    r_mcw = h_mcw.Clone(f"r_mcw_{varname}")
    persist_list += [r_mc, r_mcw]

    r_mc.Divide(h_data)
    r_mcw.Divide(h_data)

    r_mc.SetTitle("")
    r_mc.GetYaxis().SetTitle('"MC"/"Data"')
    r_mc.GetYaxis().SetTitleOffset(0.4)
    r_mc.GetYaxis().SetNdivisions(505)
    r_mc.GetYaxis().SetTitleSize(0.11)
    r_mc.GetYaxis().SetLabelSize(0.10)
    r_mc.GetXaxis().SetTitle(varname)
    r_mc.GetXaxis().SetTitleSize(0.12)
    r_mc.GetXaxis().SetLabelSize(0.10)

    r_mc.SetMinimum(0.5)
    r_mc.SetMaximum(1.5)

    r_mc.Draw("HIST")
    r_mcw.Draw("HIST SAME")

    line = ROOT.TLine(r_mc.GetXaxis().GetXmin(), 1.0, r_mc.GetXaxis().GetXmax(), 1.0)
    line.SetLineStyle(2)
    line.SetLineWidth(3)
    line.Draw()
    persist_list.append(line)

    c.SaveAs(str(out_png))
    return c

def permutation_importance_bce(model, Xva_t, yva_t, feature_names, device, n_repeats=3, seed=123):
    """
    Permutation importance using increase in BCEWithLogitsLoss on the validation set.
    Returns list of tuples: (feature_name, mean_delta_loss, std_delta_loss).
    """
    rng = np.random.default_rng(seed)
    loss_fn = nn.BCEWithLogitsLoss()

    model.eval()
    with torch.no_grad():
        base_logits = model(Xva_t)
        base_loss = float(loss_fn(base_logits, yva_t).item())

    Xva_np = Xva_t.detach().cpu().numpy()
    yva_t_dev = yva_t  # already on device

    deltas = []

    for j, name in enumerate(feature_names):
        reps = []
        for _ in range(n_repeats):
            Xp = Xva_np.copy()
            perm = rng.permutation(Xp.shape[0])
            Xp[:, j] = Xp[perm, j]

            Xp_t = torch.from_numpy(Xp).to(device)
            with torch.no_grad():
                logits = model(Xp_t)
                loss = float(loss_fn(logits, yva_t_dev).item())

            reps.append(loss - base_loss)

        deltas.append((name, float(np.mean(reps)), float(np.std(reps))))

    # sort by mean delta loss descending
    deltas.sort(key=lambda x: x[1], reverse=True)
    return base_loss, deltas



def _ensure_dir(path):
    import os
    os.makedirs(path, exist_ok=True)

def _hist1d(name, title, nbins, xmin, xmax):
    h = ROOT.TH1F(name, title, nbins, xmin, xmax)
    h.Sumw2()
    return h

def _fill_hist_from_numpy(h, values, weights=None):
    # values: 1D numpy
    if weights is None:
        for x in values:
            h.Fill(float(x))
    else:
        for x, w in zip(values, weights):
            h.Fill(float(x), float(w))

def _style_data_graph(gr):
    gr.SetMarkerStyle(20)
    gr.SetMarkerSize(1.0)
    gr.SetLineWidth(3)

def _style_hist_mc(h, color, lw=3):
    h.SetLineColor(color)
    h.SetLineWidth(lw)
    h.SetFillStyle(0)

def _normalize_to_data(h, h_data):
    # shape norm like you did: scale to same integral
    i_data = h_data.Integral(0, h_data.GetNbinsX() + 1)
    i_h    = h.Integral(0, h.GetNbinsX() + 1)
    if i_h > 0 and i_data > 0:
        h.Scale(i_data / i_h)

def _make_ratio(h_num, h_den, name):
    # return TH1 ratio with proper errors
    r = h_num.Clone(name)
    r.Divide(h_den)
    return r

def effective_n(weights):
    # Neff = (sum w)^2 / sum w^2
    w = np.asarray(weights, dtype=np.float64)
    sw  = np.sum(w)
    sw2 = np.sum(w*w)
    if sw2 <= 0:
        return 0.0
    return (sw*sw)/sw2

def _save_canvas(c, out_png, out_root_file=None):
    c.SaveAs(out_png)
    if out_root_file is not None:
        out_root_file.cd()
        c.Write(c.GetName())

def plot_train_val_dctrC_and_weights(
    outdir, outroot, C_data_train, C_data_val, C_mc_train,   C_mc_val, w_mc_train,   w_mc_val, C_mc_val_weighted=None,  # optional: if you computed C on val and want to apply weights
    nbins_C=GENERAL_NBINS, C_min=0.0, C_max=1.0, nbins_w=GENERAL_NBINS, w_min=0.0, w_max=None
):
    """
    Produces:
      - plots/dctr_C_train_vs_val.png  (and canvas in plots_dctr.root)
      - plots/weights_train_vs_val.png
    """

    _ensure_dir(outdir)

    # Decide weight histogram max automatically if not set
    if w_max is None:
        # robust upper bound: 99.5% quantile * 1.2
        q = np.quantile(np.concatenate([w_mc_train, w_mc_val]), 0.995) if (len(w_mc_train)+len(w_mc_val))>0 else 1.0
        w_max = float(max(1.0, 1.2*q))

    # -------------------------
    # 1) dctr_C train vs val
    # -------------------------
    h_data_tr = _hist1d("h_data_dctrC_train", "dctr_C;dctr_C;Events (shape norm.)", nbins_C, C_min, C_max)
    h_data_va = _hist1d("h_data_dctrC_val",   "dctr_C;dctr_C;Events (shape norm.)", nbins_C, C_min, C_max)
    h_mc_tr   = _hist1d("h_mc_dctrC_train",   "dctr_C;dctr_C;Events (shape norm.)", nbins_C, C_min, C_max)
    h_mc_va   = _hist1d("h_mc_dctrC_val",     "dctr_C;dctr_C;Events (shape norm.)", nbins_C, C_min, C_max)

    _fill_hist_from_numpy(h_data_tr, C_data_train)
    _fill_hist_from_numpy(h_data_va, C_data_val)
    _fill_hist_from_numpy(h_mc_tr,   C_mc_train)
    _fill_hist_from_numpy(h_mc_va,   C_mc_val)

    # Optional: weighted MC on validation
    h_mcw_va = None
    if C_mc_val_weighted is not None:
        Cvals = C_mc_val_weighted["C"]
        Wvals = C_mc_val_weighted["w"]
        h_mcw_va = _hist1d("h_mcw_dctrC_val", "dctr_C;dctr_C;Events (shape norm.)", nbins_C, C_min, C_max)
        _fill_hist_from_numpy(h_mcw_va, Cvals, Wvals)

    # Normalize all to data(val) integral (shape comparison)
    _normalize_to_data(h_data_tr, h_data_va)  # train normalized to val-data for apples-to-apples
    _normalize_to_data(h_mc_tr,   h_data_va)
    _normalize_to_data(h_mc_va,   h_data_va)
    if h_mcw_va is not None:
        _normalize_to_data(h_mcw_va, h_data_va)

    # Style
    _style_hist_mc(h_data_tr, ROOT.kBlack, lw=3)
    _style_hist_mc(h_data_va, ROOT.kBlack, lw=3)
    h_data_tr.SetLineStyle(2)  # dashed for train
    h_data_va.SetLineStyle(1)  # solid for val

    _style_hist_mc(h_mc_tr, ROOT.kRed, lw=3)
    _style_hist_mc(h_mc_va, ROOT.kRed, lw=3)
    h_mc_tr.SetLineStyle(2)
    h_mc_va.SetLineStyle(1)

    if h_mcw_va is not None:
        _style_hist_mc(h_mcw_va, ROOT.kBlue, lw=3)
        h_mcw_va.SetLineStyle(1)

    c1 = ROOT.TCanvas("c_dctrC_train_vs_val", "c_dctrC_train_vs_val", 900, 800)
    c1.SetLogy()
    c1.SetBottomMargin(0.12)
    c1.SetLeftMargin(0.14)
    c1.SetRightMargin(0.04)
    c1.SetTopMargin(0.06)

    # Draw order
    ymax = max(h_data_tr.GetMaximum(), h_data_va.GetMaximum(), h_mc_tr.GetMaximum(), h_mc_va.GetMaximum())
    if h_mcw_va is not None:
        ymax = max(ymax, h_mcw_va.GetMaximum())
    h_data_va.SetMaximum(1.5*ymax)
    h_data_va.SetMinimum(0.7)

    h_data_va.Draw("HIST")
    h_data_tr.Draw("HIST SAME")
    h_mc_va.Draw("HIST SAME")
    h_mc_tr.Draw("HIST SAME")
    if h_mcw_va is not None:
        h_mcw_va.Draw("HIST SAME")

    leg = ROOT.TLegend(0.58, 0.70, 0.92, 0.92)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.AddEntry(h_data_va, '"Data" val', "l")
    leg.AddEntry(h_data_tr, '"Data" train', "l")
    leg.AddEntry(h_mc_va,   '"MC" val', "l")
    leg.AddEntry(h_mc_tr,   '"MC" train', "l")
    if h_mcw_va is not None:
        leg.AddEntry(h_mcw_va, "Weighted MC val", "l")
    leg.Draw()

    # Write + save
    out_png1 = f"{outdir}/dctr_C_train_vs_val.png"
    _save_canvas(c1, out_png1, outroot)

    # -------------------------
    # 2) weights train vs val
    # -------------------------
    h_w_tr = _hist1d("h_w_train", "weights;weight;Events", nbins_w, w_min, w_max)
    h_w_va = _hist1d("h_w_val",   "weights;weight;Events", nbins_w, w_min, w_max)

    _fill_hist_from_numpy(h_w_tr, w_mc_train)
    _fill_hist_from_numpy(h_w_va, w_mc_val)

    _style_hist_mc(h_w_tr, ROOT.kRed, lw=3)
    _style_hist_mc(h_w_va, ROOT.kBlue, lw=3)
    h_w_tr.SetLineStyle(2)  # dashed train
    h_w_va.SetLineStyle(1)  # solid val

    c2 = ROOT.TCanvas("c_weights_train_vs_val", "c_weights_train_vs_val", 900, 800)
    c2.SetBottomMargin(0.12)
    c2.SetLeftMargin(0.14)
    c2.SetRightMargin(0.04)
    c2.SetTopMargin(0.06)
    c2.SetLogy(True)

    ymaxw = max(h_w_tr.GetMaximum(), h_w_va.GetMaximum())
    h_w_va.SetMaximum(4.0*ymaxw)
    h_w_va.Draw("HIST")
    h_w_tr.Draw("HIST SAME")

    leg2 = ROOT.TLegend(0.58, 0.76, 0.92, 0.92)
    leg2.SetBorderSize(0)
    leg2.SetFillStyle(0)
    leg2.AddEntry(h_w_va, '"MC" weights val', "l")
    leg2.AddEntry(h_w_tr, '"MC" weights train', "l")
    leg2.Draw()

    # Add Neff summary
    neff_tr = effective_n(w_mc_train)
    neff_va = effective_n(w_mc_val)
    n_tr = float(len(w_mc_train))
    n_va = float(len(w_mc_val))
    txt = ROOT.TLatex()
    txt.SetNDC(True)
    txt.SetTextSize(0.03)
    txt.DrawLatex(0.16, 0.9, f"Train: N={int(n_tr)}  N_eff/N={neff_tr/max(n_tr,1.0):.3f}")
    txt.DrawLatex(0.16, 0.86, f"Val  : N={int(n_va)}  N_eff/N={neff_va/max(n_va,1.0):.3f}")

    out_png1 = f"{outdir}/refinement_overtraining.png"
    out_png2 = f"{outdir}/refinement_weights.png"
    _save_canvas(c1, out_png1, outroot)        
    _save_canvas(c2, out_png2, outroot)

    # Return canvases in case you want to keep them in a list
    return c1, c2


def pack_transformer(ft):
    # store only sklearn objects (QuantileTransformer) + metadata
    return {
        "feature_names": ft.feature_names,
        "eps": ft.eps,
        "random_state": ft.random_state,
        "n_quantiles": ft.n_quantiles,
        "discrete_features": list(ft.discrete_features),
        "log_features": ft.log_features,
        "no_transform": ft.no_transform,
        "gauss_features": ft.gauss_features,
        "qt_per_feature": ft.qt_per_feature,  # dict[name] -> QuantileTransformer or None
    }

def unpack_transformer(blob):
    ft = FeatureTransformer(
        feature_names=blob["feature_names"],
        eps=blob["eps"],
        n_quantiles=blob["n_quantiles"],
        random_state=blob["random_state"],
        discrete_features=tuple(blob["discrete_features"]),
    )
    # restore derived lists exactly as trained
    ft.log_features = blob["log_features"]
    ft.no_transform = blob["no_transform"]
    ft.gauss_features = blob["gauss_features"]
    ft._name_to_idx = {n: i for i, n in enumerate(ft.feature_names)}
    ft._log_idx = np.array([ft._name_to_idx[n] for n in ft.log_features if n in ft._name_to_idx], dtype=int)
    ft.qt_per_feature = blob["qt_per_feature"]
    ft._fitted = True
    return ft


# =========================
# Main
# =========================

def main():
    global DATA_FULLSIM_GLOB, MC_FASTSIM_GLOB, TREE_NAME, PLOTS_DIR, MODELS_DIR
    global EPOCHS, BATCH_SIZE, LR, WEIGHT_CLIP, SEED, CALIB_NBINS
    global BASE_TRAIN_FEATURES, TRAIN_FEATURES, PLOT_VARS, EXTRA_PLOT_VARS

    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="", help="JSON DCTR config.")
    args = ap.parse_args()
    cfg = load_runtime_config(args.config)

    DATA_FULLSIM_GLOB = cfg["data_files"]
    MC_FASTSIM_GLOB = cfg["mc_files"]
    TREE_NAME = cfg["tree_name"]
    PLOTS_DIR = Path(cfg["plots_dir"])
    MODELS_DIR = Path(cfg["models_dir"])
    EPOCHS = int(cfg["epochs"])
    BATCH_SIZE = int(cfg["batch_size"])
    LR = float(cfg["learning_rate"])
    WEIGHT_CLIP = tuple(float(x) for x in cfg["weight_clip"])
    SEED = int(cfg["seed"])
    CALIB_NBINS = int(cfg["calibration_nbins"])
    BASE_TRAIN_FEATURES = list(cfg["features"])
    TRAIN_FEATURES = BASE_TRAIN_FEATURES[:]
    PLOT_VARS = list(cfg["plot_vars"])
    EXTRA_PLOT_VARS = list(cfg["extra_plot_vars"])
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    MODELS_DIR.mkdir(parents=True, exist_ok=True)

    ensure_root_batch()
    set_seed(SEED)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[INFO] Using device: {device}")

    data_files = expand_files(DATA_FULLSIM_GLOB)
    mc_files   = expand_files(MC_FASTSIM_GLOB)

    print(f"[INFO] Data files: {len(data_files)}")
    print(f"[INFO] MC files  : {len(mc_files)}")

    if len(data_files) == 0:
        raise RuntimeError(f"No DATA files matched: {DATA_FULLSIM_GLOB}")
    if len(mc_files) == 0:
        raise RuntimeError(f"No MC files matched: {MC_FASTSIM_GLOB}")

    # -------------------------
    # Load training features only
    # -------------------------
    data_train = load_branches_as_numpy(data_files, TRAIN_FEATURES, tree_name=TREE_NAME)
    mc_train   = load_branches_as_numpy(mc_files,   TRAIN_FEATURES, tree_name=TREE_NAME)

    X_data = stack_features(data_train, TRAIN_FEATURES)
    X_mc   = stack_features(mc_train,   TRAIN_FEATURES)

    y_data = np.ones(len(X_data), dtype="float32")
    y_mc   = np.zeros(len(X_mc), dtype="float32")

    X = np.concatenate([X_data, X_mc], axis=0)
    y = np.concatenate([y_data, y_mc], axis=0)

    # -----------------------------------------
    # Split *per-sample* (recommended): Data and MC separately
    # This gives you idx_data_train/val and idx_mc_train/val directly.
    # -----------------------------------------
    rng = np.random.default_rng(SEED)

    n_data = len(X_data)
    n_mc   = len(X_mc)

    idx_data = np.arange(n_data)
    idx_mc   = np.arange(n_mc)
    rng.shuffle(idx_data)
    rng.shuffle(idx_mc)

    n_data_tr = n_data // 2
    n_mc_tr   = n_mc // 2

    idx_data_train = idx_data[:n_data_tr]
    idx_data_val   = idx_data[n_data_tr:]

    idx_mc_train = idx_mc[:n_mc_tr]
    idx_mc_val   = idx_mc[n_mc_tr:]

    Xtr = np.concatenate([X_data[idx_data_train], X_mc[idx_mc_train]], axis=0)
    ytr = np.concatenate([np.ones(len(idx_data_train), dtype="float32"),np.zeros(len(idx_mc_train),   dtype="float32")], axis=0)

    Xva = np.concatenate([X_data[idx_data_val], X_mc[idx_mc_val]], axis=0)
    yva = np.concatenate([np.ones(len(idx_data_val), dtype="float32"), np.zeros(len(idx_mc_val),   dtype="float32")], axis=0)

    # Optional: shuffle within train and within val
    tr_perm = rng.permutation(len(Xtr))
    va_perm = rng.permutation(len(Xva))
    Xtr, ytr = Xtr[tr_perm], ytr[tr_perm]
    Xva, yva = Xva[va_perm], yva[va_perm]
    

    Xtr_t = torch.from_numpy(Xtr).to(device)
    ytr_t = torch.from_numpy(ytr).to(device)
    Xva_t = torch.from_numpy(Xva).to(device)
    yva_t = torch.from_numpy(yva).to(device)

    # -------------------------
    # Fit transforms on TRAIN ONLY (same as anomaly trainer)
    # -------------------------
    ft = FeatureTransformer(
        TRAIN_FEATURES,
        eps=1e-6,
        n_quantiles=2000,
        random_state=SEED,
        discrete_features=("nJetSelected",),
    )
    ft.fit(Xtr)
    
    # Transform train/val (these are what the network trains on)
    Xtr_t_np = ft.transform(Xtr)
    Xva_t_np = ft.transform(Xva)
        
    # Torch tensors + loaders
    Xtr_t = torch.from_numpy(Xtr_t_np).to(device)
    ytr_t = torch.from_numpy(ytr).to(device)
    Xva_t = torch.from_numpy(Xva_t_np).to(device)
    yva_t = torch.from_numpy(yva).to(device)
    
    tr_loader = DataLoader(TensorDataset(Xtr_t, ytr_t), batch_size=BATCH_SIZE, shuffle=True, drop_last=False)
    va_loader = DataLoader(TensorDataset(Xva_t, yva_t), batch_size=BATCH_SIZE, shuffle=False, drop_last=False)



    # -------------------------
    # Model
    # -------------------------
    model = MLP(in_dim=len(TRAIN_FEATURES)).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=LR)
    loss_fn = nn.BCEWithLogitsLoss()

    best_val = float("inf")
    best_state = None

    train_losses = []
    val_losses = []

    # -------------------------
    # Train
    # -------------------------
    for epoch in range(1, EPOCHS + 1):
        model.train()
        tr_loss_sum = 0.0
        tr_n = 0
        for xb, yb in tr_loader:
            opt.zero_grad()
            logits = model(xb)
            loss = loss_fn(logits, yb)
            loss.backward()
            opt.step()
            tr_loss_sum += float(loss.item()) * len(xb)
            tr_n += len(xb)

        tr_loss = tr_loss_sum / max(tr_n, 1)

        model.eval()
        
        # ------------------------------------------------
        # Compute dctr_C on ALL data and ALL mc (for diagnostics)
        # ------------------------------------------------
        with torch.no_grad():
            X_data_n = ft.transform(X_data)
            X_mc_n   = ft.transform(X_mc)

            C_data_all = sigmoid_np(model(torch.from_numpy(X_data_n).to(device)).detach().cpu().numpy()).astype("float32")
            C_mc_all   = sigmoid_np(model(torch.from_numpy(X_mc_n).to(device)).detach().cpu().numpy()).astype("float32")

    
        eps = 1e-6
        w_mc_all = (C_mc_all / np.maximum(1.0 - C_mc_all, eps)).astype("float32")
        w_mc_all = np.clip(w_mc_all, WEIGHT_CLIP[0], WEIGHT_CLIP[1]).astype("float32")

        
        va_loss_sum = 0.0
        va_n = 0
        with torch.no_grad():
            for xb, yb in va_loader:
                logits = model(xb)
                loss = loss_fn(logits, yb)
                va_loss_sum += float(loss.item()) * len(xb)
                va_n += len(xb)
        va_loss = va_loss_sum / max(va_n, 1)

        train_losses.append(tr_loss)
        val_losses.append(va_loss)

        if va_loss < best_val:
            best_val = va_loss
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

        if epoch == 1 or epoch % 1 == 0:
            print(f"[INFO] epoch {epoch:4d}/{EPOCHS}  train={tr_loss:.6f}  val={va_loss:.6f}  best={best_val:.6f}")

    # Save best model
    out_pt = MODELS_DIR / "dctr_best.pt"
    torch.save(
        {
            "state_dict": best_state,
            "features": TRAIN_FEATURES,
            "best_val_loss": best_val,
            "transform": {
                "type": "log10_pt + quantile_to_normal",
                "blob": pack_transformer(ft),
            },
        },
        str(out_pt),
    )

    print(f"[INFO] Saved best model to {out_pt}")

    # Load best into model
    model.load_state_dict(best_state)
    model.eval()
    
    # -------------------------
    # Feature importance (permutation) -> write text file next to checkpoint
    # -------------------------
    base_loss, imps = permutation_importance_bce(
        model=model,     Xva_t=Xva_t,     yva_t=yva_t,     feature_names=TRAIN_FEATURES,     device=device,     n_repeats=3,     seed=SEED, )

    imp_path = out_pt.with_suffix("").with_name(out_pt.stem + "_importance.txt")
    # Example: models/dctr_best_importance.txt
    with open(imp_path, "w") as fp:
        fp.write("# Permutation importance on validation set\n")
        fp.write(f"# Baseline val BCE loss: {base_loss:.8f}\n")
        fp.write(f"# Repeats per feature: 3\n")
        fp.write("# Columns: rank  feature  mean_delta_loss  std_delta_loss\n")
        for i, (name, mu, sd) in enumerate(imps, start=1):
            fp.write(f"{i:3d}  {name:20s}  {mu: .8e}  {sd: .8e}\n")

    print(f"[INFO] Wrote feature importance to {imp_path}")
    

    # -------------------------
    # Loss plot
    # -------------------------
    persist = []

    c_loss = ROOT.TCanvas("c_loss", "loss", 900, 700)
    c_loss.SetGridy()
    c_loss.SetGridx()   
    c_loss.SetLeftMargin(1.2*c_loss.GetLeftMargin()) 
    persist.append(c_loss)

    g_tr = ROOT.TGraph(EPOCHS)
    g_va = ROOT.TGraph(EPOCHS)
    persist += [g_tr, g_va]

    for i in range(EPOCHS):
        g_tr.SetPoint(i, i + 1, train_losses[i])
        g_va.SetPoint(i, i + 1, val_losses[i])

    g_tr.SetLineWidth(3)
    g_va.SetLineWidth(3)
    g_tr.SetLineColor(ROOT.kBlue + 1)
    g_va.SetLineColor(ROOT.kRed + 1)

    g_tr.SetTitle("")
    g_tr.GetXaxis().SetTitle("Epoch")
    g_tr.GetYaxis().SetTitle("BCE loss")
    g_tr.GetXaxis().SetTitleSize(0.05)
    g_tr.GetYaxis().SetTitleSize(0.05)
    g_tr.GetXaxis().SetLabelSize(0.045)
    g_tr.GetYaxis().SetLabelSize(0.045)

    # --- y-range: based on the minimum loss seen (train+val, or just val)
    min_val = min(val_losses)                         # only validation
    min_any = min(min(train_losses), min(val_losses)) # train + validation
    
    min_ref = min_any  # <-- choose min_val if you want *only* validation
    
    # Guard against weird negative/zero
    min_ref = max(min_ref, 1e-9)
    
    ymin = 0.97 * min_ref
    ymax = 1.2 * min_ref

    g_tr.GetYaxis().SetTitleOffset(1.2)
    g_tr.Draw("AL")
    g_tr.GetYaxis().SetRangeUser(ymin, ymax)
    g_va.Draw("L SAME")

    leg = ROOT.TLegend(0.60, 0.75, 0.90, 0.90)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    leg.AddEntry(g_tr, "Train", "l")
    leg.AddEntry(g_va, "Validation", "l")
    leg.Draw()
    persist.append(leg)

    loss_png = PLOTS_DIR / "refine_loss.png"
    c_loss.SaveAs(str(loss_png))
    print(f"[INFO] Wrote {loss_png}")

    # -------------------------
    # Calibration plot (on validation set) with vertical error bars
    # -------------------------
    with torch.no_grad():
        logits_va = model(Xva_t).detach().cpu().numpy()
    C_va = sigmoid_np(logits_va)

    yva_np = yva.astype("int32")  # 1=data, 0=mc

    bins = np.linspace(0.0, 1.0, CALIB_NBINS + 1)
    centers = 0.5 * (bins[:-1] + bins[1:])
    halfwidth = 0.5 * (bins[1:] - bins[:-1])

    emp = np.full(CALIB_NBINS, np.nan, dtype="float64")
    err = np.full(CALIB_NBINS, np.nan, dtype="float64")

    for i in range(CALIB_NBINS):
        lo, hi = bins[i], bins[i + 1]
        m = (C_va >= lo) & (C_va < hi)
        n = int(np.sum(m))
        if n <= 0:
            continue
        k = int(np.sum(yva_np[m]))  # number of "data" in bin
        p = k / n
        # binomial standard error on p
        se = np.sqrt(max(p * (1.0 - p) / n, 0.0))
        emp[i] = p
        err[i] = se

    # Build ROOT plot
    c_cal = ROOT.TCanvas("c_cal", "calibration", 900, 700)
    persist.append(c_cal)

    # Use TGraphErrors with vertical error bars (x errors optional; set to 0 or half-bin-width)
    g_emp = ROOT.TGraphErrors()
    persist.append(g_emp)

    ip = 0
    for i in range(CALIB_NBINS):
        if np.isfinite(emp[i]):
            g_emp.SetPoint(ip, float(centers[i]), float(emp[i]))
            g_emp.SetPointError(ip, 0.0, float(err[i]))  # vertical-only errors
            ip += 1

    g_emp.SetMarkerStyle(20)
    g_emp.SetMarkerSize(1.0)
    g_emp.SetLineWidth(3)
    g_emp.SetLineColor(ROOT.kBlue + 1)
    g_emp.SetMarkerColor(ROOT.kBlue + 1)

    g_emp.SetTitle("")
    g_emp.GetXaxis().SetTitle("Predicted C = P(Data | x)")
    g_emp.GetYaxis().SetTitle("Empirical Data/(Data+MC)")
    g_emp.GetXaxis().SetTitleSize(0.05)
    g_emp.GetYaxis().SetTitleSize(0.05)
    g_emp.GetXaxis().SetLabelSize(0.045)
    g_emp.GetYaxis().SetLabelSize(0.045)
    g_emp.GetYaxis().SetTitleOffset(0.85)
    g_emp.GetYaxis().SetRangeUser(0.0, 1.0)

    g_emp.Draw("AP")     # points+axes
    g_emp.Draw("P SAME") # ensure points show
    g_emp.Draw("E SAME") # error bars

    diag = ROOT.TLine(0.0, 0.0, 1.0, 1.0)
    diag.SetLineStyle(2)
    diag.SetLineWidth(3)
    diag.Draw()
    persist.append(diag)

    leg = ROOT.TLegend(0.15, 0.78, 0.45, 0.9)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    leg.AddEntry(g_emp, "Validation bins", "lep")
    leg.AddEntry(diag, "Ideal", "l")
    leg.Draw()
    persist.append(leg)

    cal_png = PLOTS_DIR / "calibration.png"
    c_cal.SaveAs(str(cal_png))
    print(f"[INFO] Wrote {cal_png}")

    # -------------------------
    # Apply model to MC DY files: write *_scored_weights.root
    # -------------------------
    print("[INFO] Writing weighted MC clones with new branches (dctr_logit, dctr_C, dctr_w)")

    for fpath in mc_files:
        with uproot.open(fpath) as f:
            tree_name, tree = get_flat_tree(f, preferred=TREE_NAME)
            keys = [k.decode() if isinstance(k, bytes) else k for k in tree.keys()]

            # load TRAIN_FEATURES from this file (missing -> zeros)
            dct = {}
            for b in TRAIN_FEATURES:
                if b in keys:
                    dct[b] = np.asarray(tree[b].array(library="np"))
                else:
                    dct[b] = np.zeros(tree.num_entries, dtype="float32")

            Xf = stack_features(dct, TRAIN_FEATURES)
            Xf = ft.transform(Xf)
            Xf_t = torch.from_numpy(Xf).to(device)



            with torch.no_grad():
                logit = model(Xf_t).detach().cpu().numpy().astype("float32")
            C = sigmoid_np(logit).astype("float32")

            # weight = C/(1-C)
            eps = 1e-6
            w = (C / np.maximum(1.0 - C, eps)).astype("float32")

            # clip weights
            w = np.clip(w, WEIGHT_CLIP[0], WEIGHT_CLIP[1]).astype("float32")

            out_name = str(Path(fpath).with_suffix("").as_posix()) + "_weights.root"
            out_name = out_name.replace(".root_weights.root", "_weights.root")  # safety if suffix already .root
            out_path = Path(out_name)
            # keep in same dir as input (or change to skims/ if you prefer)
            # out_path = Path("skims") / out_path.name

            # clone all existing branches + add new ones
            data_all = tree.arrays(library="ak")
            # awkward->numpy dict for uproot writing
            out_dict = {k: np.asarray(data_all[k]) for k in data_all.fields}
            out_dict["dctr_logit"] = logit
            out_dict["dctr_C"] = C
            out_dict["dctr_w"] = w

        with uproot.recreate(str(out_path)) as fout:
            fout[tree_name] = out_dict

        print(f"  - wrote {out_path}")

    # -------------------------
    # Make comparison plots in DY control region:
    #   Data vs MC vs weighted MC
    #   Include anomaly score in plots, but not training inputs.
    # -------------------------
    print("[INFO] Building comparison plots (Data vs MC vs weighted MC)")

    # Load plot vars from original data + original MC
    data_plot = load_branches_as_numpy(data_files, PLOT_VARS, tree_name=TREE_NAME)
    mc_plot   = load_branches_as_numpy(mc_files,   PLOT_VARS, tree_name=TREE_NAME)

    # Compute DCTR scores on the same samples for plotting (dctr_C)
    X_data_plot = ft.transform(stack_features(data_plot, TRAIN_FEATURES))
    X_mc_plot   = ft.transform(stack_features(mc_plot,   TRAIN_FEATURES))




    with torch.no_grad():
        logit_data = model(torch.from_numpy(X_data_plot).to(device)).detach().cpu().numpy()
        logit_mc   = model(torch.from_numpy(X_mc_plot).to(device)).detach().cpu().numpy()

    data_plot["dctr_C"] = sigmoid_np(logit_data).astype("float32")
    mc_plot["dctr_C"]   = sigmoid_np(logit_mc).astype("float32")

    # weights for MC for plotting
    w_mc = (mc_plot["dctr_C"] / np.maximum(1.0 - mc_plot["dctr_C"], 1e-6)).astype("float32")
    w_mc = np.clip(w_mc, WEIGHT_CLIP[0], WEIGHT_CLIP[1]).astype("float32")

    # Root file for plots
    plots_root = str(PLOTS_DIR / "plots_dctr.root")
    fout = ROOT.TFile(plots_root, "RECREATE")
    persist.append(fout)

    # Colors
    col_data = ROOT.kBlack
    col_mc   = ROOT.kRed + 1
    col_mcw  = ROOT.kBlue + 1

    # For persistence
    all_canv = []

    for var in (PLOT_VARS + EXTRA_PLOT_VARS):
        if var not in data_plot or var not in mc_plot:
            print(f"[WARN] missing var {var} in one sample; skipping")
            continue

        xD = data_plot[var].astype("float32", copy=False)
        xM = mc_plot[var].astype("float32", copy=False)

        # data weights are 1
        wD = np.ones_like(xD, dtype="float32")
        wM = np.ones_like(xM, dtype="float32")
        wW = w_mc

        nb, xmn, xmx = infer_binning(xD, xM, var)

        h_data = make_hist_from_numpy(f"h_data_{var}", var, xD, wD, nb, xmn, xmx)
        h_mc   = make_hist_from_numpy(f"h_mc_{var}",   var, xM, wM, nb, xmn, xmx)
        h_mcw  = make_hist_from_numpy(f"h_mcw_{var}",  var, xM, wW, nb, xmn, xmx)

        persist += [h_data, h_mc, h_mcw]

        style_hist(h_data, col_data, marker_style=20, line_width=2)
        style_hist(h_mc,   col_mc,   marker_style=1,  line_width=2)
        style_hist(h_mcw,  col_mcw,  marker_style=1,  line_width=2)

        out_png = PLOTS_DIR / f"refine_{var}.png"
        c = make_ratio_canvas(var, h_data, h_mc, h_mcw, persist, out_png)
        all_canv.append(c)

        fout.cd()
        c.Write()
        #h_data.Write()
        #h_mc.Write()
        #h_mcw.Write()

    # Also store loss + calibration canvases
    c_loss.Write()
    c_cal.Write()

    # ------------------------------------------------
    # Diagnostic plots: train vs val dctr_C and weights
    # ------------------------------------------------
    diag_root = ROOT.TFile(str(PLOTS_DIR / "plots_dctr.root"), "UPDATE")
    persist.append(diag_root)

    C_data_train = C_data_all[idx_data_train]
    C_data_val   = C_data_all[idx_data_val]
    C_mc_train   = C_mc_all[idx_mc_train]
    C_mc_val     = C_mc_all[idx_mc_val]
    w_mc_train   = w_mc_all[idx_mc_train]
    w_mc_val     = w_mc_all[idx_mc_val]

    # Use the helper you added earlier
    canv1, canv2 = plot_train_val_dctrC_and_weights(
        outdir=str(PLOTS_DIR),     outroot=diag_root,     C_data_train=C_data_train,     C_data_val=C_data_val,     C_mc_train=C_mc_train,     C_mc_val=C_mc_val,     w_mc_train=w_mc_train,     w_mc_val=w_mc_val,     C_mc_val_weighted={"C": C_mc_val, "w": w_mc_val},  # overlay weighted val too
        nbins_C=20, C_min=0.0, C_max=1.0,     nbins_w=20, w_min=0.0, w_max=None
    )
    persist += [canv1, canv2]

    diag_root.Close()
    
    print(f"[INFO] Wrote {plots_root}")
    if args.config:
        with open(PLOTS_DIR / "dctr_config_used.json", "w") as fp:
            json.dump(cfg, fp, indent=2, sort_keys=True)
            fp.write("\n")
    print("[DONE]")


if __name__ == "__main__":
    main()

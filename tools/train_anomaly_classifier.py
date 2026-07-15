#!/usr/bin/env python3
import argparse
import json
import numpy as np
import uproot
from pathlib import Path

from sklearn.ensemble import GradientBoostingClassifier
from sklearn.metrics import log_loss
from sklearn.model_selection import train_test_split
import matplotlib.pyplot as plt

from sklearn.preprocessing import QuantileTransformer
import joblib
from utils import get_flat_tree

"""
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
"""

TRAINING_DIR = Path("skims")
SCORED_DIR = Path("skims")
PLOTS_DIR = Path("plots")

SCORED_DIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

TREE_NAME = "Events"


def load_runtime_config(path):
    cfg = {
        "training_dir": "skims",
        "scored_dir": "skims",
        "plots_dir": "plots",
        "tree_name": "Events",
        "inputs": {
            "data": "data.root",
            "model": "bkgmodel_znunu.root",
            "proxy": "bkgproxy_mumu.root",
            "proxy_mc": "bkgproxy_mumu_mc.root",
            "crosscheck": "bkgproxy_elel.root",
            "crosscheck_mc": "bkgproxy_elel_mc.root"
        },
        "features": [],
        "test_size": 0.5,
        "random_state": 42,
        "classifier": {
            "max_depth": 3,
            "learning_rate": 0.1,
            "n_estimators": 200,
            "min_samples_leaf": 50
        }
    }
    if path:
        with open(path) as fp:
            user_cfg = json.load(fp)
        cfg.update({k: v for k, v in user_cfg.items() if k != "inputs" and k != "classifier"})
        cfg["inputs"].update(user_cfg.get("inputs", {}))
        cfg["classifier"].update(user_cfg.get("classifier", {}))
    return cfg


def discover_feature_branches(root_path):
    """
    From the flat ROOT file, decide which branches to use as features:
    all branches starting with 'Jet' plus 'nJetSelected'.
    """
    print(f"[INFO] Discovering feature branches in {root_path}")
    with uproot.open(root_path) as f:
        _, tree = get_flat_tree(f, preferred=TREE_NAME)
        keys = tree.keys()

    feature_branches = [k for k in keys if k.startswith("Jet")]
    if "nJetSelected" in keys:
        feature_branches.append("nJetSelected")

    feature_branches.append('ptmiss')
    feature_branches = sorted(feature_branches)
    print(f"[INFO] Using {len(feature_branches)} feature branches:")
    for b in feature_branches:
        print(f"  - {b}")
    return feature_branches


def load_sample_features(root_path, feature_branches):
    """
    Load features and isSignal label from a flat ROOT file.
    """
    print(f"[INFO] Loading sample from {root_path}")
    with uproot.open(root_path) as f:
        _, tree = get_flat_tree(f, preferred=TREE_NAME)
        arrays = tree.arrays(feature_branches + ["isSignal"], library="np")

    X = np.column_stack([arrays[b] for b in feature_branches])
    isSignal = arrays["isSignal"].astype(np.int32)
    return X, isSignal


def compute_learning_curves(clf, X_train, y_train, X_val, y_val, out_path):
    train_losses = []
    val_losses = []

    # staged_predict_proba yields probabilities after each boosting stage
    staged_train = list(clf.staged_predict_proba(X_train))
    staged_val = list(clf.staged_predict_proba(X_val))

    for y_pred_train, y_pred_val in zip(staged_train, staged_val):
        train_losses.append(log_loss(y_train, y_pred_train[:, 1]))
        val_losses.append(log_loss(y_val, y_pred_val[:, 1]))

    stages = np.arange(1, len(train_losses) + 1)
    plt.figure(figsize=(7, 5))
    plt.plot(stages, train_losses, label="Train loss")
    plt.plot(stages, val_losses, label="Validation loss")
    plt.xlabel("Boosting stage")
    plt.ylabel("Log loss")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_path)
    print(f"[INFO] Saved learning curves to {out_path}")


def write_scored_root(input_root, output_root, scores, isTrain, isSignal_override=None):
    """
    Clone input_root into output_root, adding anomalyScore and isTrain branches.
    Works on flat ROOT files (all branches 1D numpy arrays).
    """
    print(f"[INFO] Writing scored file: {output_root}")
    with uproot.open(input_root) as f:
        tree_name, tree = get_flat_tree(f, preferred=TREE_NAME)
        arrs = tree.arrays(library="np")

    n_events = len(arrs["nJetSelected"])
    assert len(scores) == n_events
    assert len(isTrain) == n_events

    arrs["anomalyScore"] = scores.astype(np.float32)
    arrs["isTrain"] = isTrain.astype(np.int32)

    if isSignal_override is not None:
        assert len(isSignal_override) == n_events
        arrs["isSignal"] = isSignal_override.astype(np.int32)
    elif "isSignal" not in arrs:
        arrs["isSignal"] = np.zeros(n_events, dtype=np.int32)

    with uproot.recreate(output_root) as fout:
        fout[tree_name] = arrs

class FeatureTransformer:
    """
    - log10 on pt variables (ptmiss, Jet*_pt)
    - Gaussianize other continuous variables via QuantileTransformer
    - leave nJetSelected unchanged
    Handles padded zeros by:
      * log vars: keep 0 -> 0, else log10(x)
      * gaussian vars: keep 0 -> 0, fit QT on nonzero entries only
    """
    def __init__(self, feature_branches, eps=1e-6, n_quantiles=2000, random_state=42):
        self.feature_branches = list(feature_branches)
        self.eps = eps
        self.random_state = random_state

        self.log_features = [b for b in self.feature_branches
                             if (b == "ptmiss") or (b.startswith("Jet") and b.endswith("_pt"))]

        self.no_transform = ["nJetSelected"]

        # "continuous non-pt" = everything else except nJetSelected
        self.gauss_features = [b for b in self.feature_branches
                               if (b not in self.log_features) and (b not in self.no_transform)]

        self.qt = QuantileTransformer(
            n_quantiles=n_quantiles,
            output_distribution="normal",
            subsample=int(1e9),  # effectively "no subsample" in sklearn
            random_state=random_state,
            copy=True,
        )

        # indices for fast column ops
        self._name_to_idx = {n: i for i, n in enumerate(self.feature_branches)}
        self._log_idx = np.array([self._name_to_idx[n] for n in self.log_features], dtype=int)
        self._gauss_idx = np.array([self._name_to_idx[n] for n in self.gauss_features], dtype=int)
        self._keep_idx = np.array([self._name_to_idx[n] for n in self.no_transform if n in self._name_to_idx], dtype=int)

        self._fitted = False

    def fit(self, X_train):
        # Fit QT on nonzero entries only, feature-by-feature
        if len(self.gauss_features) == 0:
            self._fitted = True
            return self

        Xg = X_train[:, self._gauss_idx].astype(np.float64, copy=True)

        # Build a 2D array of samples for QT fit that excludes padded zeros per feature.
        # We'll do it by stacking per-feature vectors and fitting QT on the full matrix,
        # but we must avoid zeros dominating quantiles.
        #
        # Strategy:
        #   For each gauss feature, select nonzero values.
        #   To fit a *single* QuantileTransformer across multiple features, sklearn expects full matrix.
        #   So instead, we fit one QT per feature (more correct anyway).
        self.qt_per_feature = {}
        for j, name in enumerate(self.gauss_features):
            col = Xg[:, j]
            mask = (col != 0.0) & np.isfinite(col)
            vals = col[mask].reshape(-1, 1)
            if vals.shape[0] < 10:
                # too few values to fit; skip (identity)
                self.qt_per_feature[name] = None
                continue
            qt = QuantileTransformer(
                n_quantiles=min(2000, vals.shape[0]),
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

        # gaussianize (Quantile->Normal), keep zeros as zero
        for name in self.gauss_features:
            idx = self._name_to_idx[name]
            qt = self.qt_per_feature.get(name, None)
            if qt is None:
                continue
            col = Xt[:, idx].astype(np.float64, copy=True)
            mask = (col != 0.0) & np.isfinite(col)
            if np.any(mask):
                col_t = col.copy()
                col_t[mask] = qt.transform(col[mask].reshape(-1, 1)).reshape(-1)
                Xt[:, idx] = col_t.astype(np.float32)

        # nJetSelected untouched automatically

        return Xt


def main():
    global TRAINING_DIR, SCORED_DIR, PLOTS_DIR, TREE_NAME

    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="", help="JSON training config.")
    args = ap.parse_args()
    cfg = load_runtime_config(args.config)

    TRAINING_DIR = Path(cfg["training_dir"])
    SCORED_DIR = Path(cfg["scored_dir"])
    PLOTS_DIR = Path(cfg["plots_dir"])
    TREE_NAME = cfg["tree_name"]
    SCORED_DIR.mkdir(parents=True, exist_ok=True)
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    data_root = TRAINING_DIR / cfg["inputs"]["data"]
    model_root = TRAINING_DIR / cfg["inputs"]["model"]
    proxy_root = TRAINING_DIR / cfg["inputs"]["proxy"]
    crosscheck_root = TRAINING_DIR / cfg["inputs"]["crosscheck"] if cfg["inputs"].get("crosscheck") else None
    proxy_mc_root = TRAINING_DIR / cfg["inputs"]["proxy_mc"]
    crosscheck_mc_root = TRAINING_DIR / cfg["inputs"]["crosscheck_mc"] if cfg["inputs"].get("crosscheck_mc") else None

    # discover features from data.root
    feature_branches = cfg["features"] or discover_feature_branches(data_root)

    # load features
    X_data, isSignal_data = load_sample_features(data_root, feature_branches)
    X_proxy, _ = load_sample_features(proxy_root, feature_branches)
    X_proxy_mc, _ = load_sample_features(proxy_mc_root, feature_branches)
    
    if crosscheck_root is not None and crosscheck_root.exists():
        X_crosscheck, _ = load_sample_features(crosscheck_root, feature_branches)
    else:
        X_crosscheck = np.zeros((0, len(feature_branches)), dtype=np.float32)
    if crosscheck_mc_root is not None and crosscheck_mc_root.exists():
        X_crosscheck_mc, _ = load_sample_features(crosscheck_mc_root, feature_branches)
    else:
        X_crosscheck_mc = np.zeros((0, len(feature_branches)), dtype=np.float32)

    # model: same feature set, isSignal exists but is always 0
    print(f"[INFO] Loading background model features from {model_root}")
    with uproot.open(model_root) as f:
        _, tree = get_flat_tree(f, preferred=TREE_NAME)
        arrs_model = tree.arrays(feature_branches + ["isSignal"], library="np")
    X_model = np.column_stack([arrs_model[b] for b in feature_branches])
    isSignal_model = arrs_model["isSignal"].astype(np.int32)

    N_data = X_data.shape[0]    
    N_proxy = X_proxy.shape[0]
    N_proxy_mc = X_proxy_mc.shape[0]
    N_model = X_model.shape[0]    
    N_crosscheck = X_crosscheck.shape[0]
    N_crosscheck_mc = X_crosscheck_mc.shape[0]
    
    print(f"[INFO] X_data  shape: {X_data.shape}")
    print(f"[INFO] X_proxy shape: {X_proxy.shape}")
    print(f"[INFO] X_model shape: {X_model.shape}")

    # build training set: data (1) vs proxy (0)
    X_all = np.concatenate([X_data, X_proxy], axis=0)
    y_all = np.concatenate(
        [np.ones(N_data, dtype=int), np.zeros(N_proxy, dtype=int)], axis=0
    )
    indices = np.arange(len(X_all))

    X_train, X_val, y_train, y_val, idx_train, idx_val = train_test_split(
        X_all,
        y_all,
        indices,
        test_size=float(cfg["test_size"]),
        random_state=int(cfg["random_state"]),
        stratify=y_all,
        shuffle=True,
    )
    
    # -------------------------
    # Fit transforms on TRAIN ONLY
    # -------------------------
    ft = FeatureTransformer(feature_branches, eps=1e-6, n_quantiles=2000, random_state=int(cfg["random_state"]))
    ft.fit(X_train)

    # Apply transforms
    X_train_t = ft.transform(X_train)
    X_val_t   = ft.transform(X_val)
    X_data_t  = ft.transform(X_data)
    X_proxy_t = ft.transform(X_proxy)
    X_model_t = ft.transform(X_model)
    X_proxy_mc_t = ft.transform(X_proxy_mc)
    X_crosscheck_t = ft.transform(X_crosscheck)
    X_crosscheck_mc_t = ft.transform(X_crosscheck_mc)    

    # Optional: persist transformer for later scoring / reproducibility
    joblib.dump(ft, PLOTS_DIR / "feature_transformer.joblib")
    print(f"[INFO] Saved feature transformer to {PLOTS_DIR / 'feature_transformer.joblib'}")
    

    print(f"[INFO] Training set size: {X_train.shape[0]}, crosscheck: {X_val.shape[0]}")

    clf = GradientBoostingClassifier(
        max_depth=int(cfg["classifier"]["max_depth"]),
        learning_rate=float(cfg["classifier"]["learning_rate"]),
        n_estimators=int(cfg["classifier"]["n_estimators"]),
        min_samples_leaf=int(cfg["classifier"]["min_samples_leaf"]),
        random_state=int(cfg["random_state"]),
    )

    clf.fit(X_train_t, y_train)
    train_acc = clf.score(X_train_t, y_train)
    val_acc = clf.score(X_val_t, y_val)
    print(f"[INFO] Train accuracy: {train_acc:.4f}")
    print(f"[INFO] Val accuracy  : {val_acc:.4f}")

    # learning curves
    lc_path = PLOTS_DIR / "learning_curves.png"
    compute_learning_curves(clf, X_train_t, y_train, X_val_t, y_val, lc_path)

    # scores for each sample
    print("[INFO] Computing anomaly scores...")
    data_scores = clf.predict_proba(X_data_t)[:, 1]
    proxy_scores = clf.predict_proba(X_proxy_t)[:, 1]
    model_scores = clf.predict_proba(X_model_t)[:, 1]
    proxy_mc_scores = clf.predict_proba(X_proxy_mc_t)[:, 1]

    crosscheck_scores = clf.predict_proba(X_crosscheck_t)[:, 1] if len(X_crosscheck_t) else np.zeros(0, dtype=np.float32)
    crosscheck_mc_scores = clf.predict_proba(X_crosscheck_mc_t)[:, 1] if len(X_crosscheck_mc_t) else np.zeros(0, dtype=np.float32)

    # build isTrain flags per event
    isTrain_data = np.zeros(N_data, dtype=np.int32)
    isTrain_proxy = np.zeros(N_proxy, dtype=np.int32)    
    
    for idx in idx_train:
        if idx < N_data:
            isTrain_data[idx] = 1
        else:
            j = idx - N_data
            isTrain_proxy[j] = 1

    # write scored ROOT files
    write_scored_root(
        data_root,
        SCORED_DIR / "data_scored.root",
        scores=data_scores,
        isTrain=isTrain_data,
        isSignal_override=isSignal_data,
    )

    # proxy: isSignal=0 for everything
    isSignal_proxy = np.zeros(N_proxy, dtype=np.int32)
    write_scored_root(
        proxy_root,
        SCORED_DIR / f"{proxy_root.stem}_scored{proxy_root.suffix}",
        scores=proxy_scores,
        isTrain=isTrain_proxy,
        isSignal_override=isSignal_proxy,
    )
    
    isSignal_proxy_mc = np.zeros(N_proxy_mc, dtype=np.int32)
    isTrain_proxy_mc = np.zeros(N_proxy_mc, dtype=np.int32)
    write_scored_root(
        proxy_mc_root,
        SCORED_DIR / f"{proxy_mc_root.stem}_scored{proxy_mc_root.suffix}",
        scores=proxy_mc_scores,
        isTrain=isTrain_proxy_mc,
        isSignal_override=isSignal_proxy_mc,
    )        

    isTrain_model = np.zeros(N_model, dtype=np.int32)  # never used in training
    write_scored_root(
        model_root,
        SCORED_DIR / "bkgmodel_nunu_scored.root",
        scores=model_scores,
        isTrain=isTrain_model,
        isSignal_override=isSignal_model,
    )
    
    if crosscheck_root is not None and crosscheck_root.exists():
        isSignal_crosscheck = np.zeros(N_crosscheck, dtype=np.int32)
        isTrain_crosscheck = np.zeros(N_crosscheck, dtype=np.int32)
        write_scored_root(
            crosscheck_root,
            SCORED_DIR / f"{crosscheck_root.stem}_scored{crosscheck_root.suffix}",
            scores=crosscheck_scores,
            isTrain=isTrain_crosscheck,
            isSignal_override=isSignal_crosscheck,
        )

    if crosscheck_mc_root is not None and crosscheck_mc_root.exists():
        isSignal_crosscheck_mc = np.zeros(N_crosscheck_mc, dtype=np.int32)
        isTrain_crosscheck_mc = np.zeros(N_crosscheck_mc, dtype=np.int32)
        write_scored_root(
            crosscheck_mc_root,
            SCORED_DIR / f"{crosscheck_mc_root.stem}_scored{crosscheck_mc_root.suffix}",
            scores=crosscheck_mc_scores,
            isTrain=isTrain_crosscheck_mc,
            isSignal_override=isSignal_crosscheck_mc,
        )

    if args.config:
        with open(PLOTS_DIR / "anomaly_training_config_used.json", "w") as fp:
            json.dump(cfg, fp, indent=2, sort_keys=True)
            fp.write("\n")

    print("[DONE] Wrote scored ROOT files and anomaly-training diagnostics")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3

import argparse
import json
import numpy as np
import uproot
import torch
from pathlib import Path
import awkward as ak
from utils import get_flat_tree

"""
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
"""

# -------------------------
# Inputs
# -------------------------
inputs = [
    "skims/bkgmodel_znunu_scored.root",
    "skims/bkgproxy_elel_mc_scored.root",    
]

model_pt = "models/dctr_best.pt"


# -------------------------
# Config
# -------------------------
TREE_NAME = "Events"
WEIGHT_CLIP = (0.0, 20.0)
EPS = 1e-6


# -------------------------
# Helpers
# -------------------------
def sigmoid_np(x):
    return 1.0 / (1.0 + np.exp(-x))


def stack_features(dct, feature_list, n):
    """
    Stack 1D arrays into an (n, nfeat) float32 matrix.
    Missing/empty/wrong-length arrays become zeros (or truncated).
    """
    cols = []
    for k in feature_list:
        a = dct.get(k, None)
        if a is None:
            a = np.zeros(n, dtype="float32")
        a = np.asarray(a, dtype="float32")

        if a.shape[0] != n:
            if a.shape[0] == 0:
                a = np.zeros(n, dtype="float32")
            else:
                a = a[:n].astype("float32", copy=False)
                if a.shape[0] < n:
                    pad = np.zeros(n - a.shape[0], dtype="float32")
                    a = np.concatenate([a, pad], axis=0)

        cols.append(a.reshape(n, 1))

    X = np.concatenate(cols, axis=1).astype("float32", copy=False)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    return X


# -------------------------
# Main logic
# -------------------------
def apply_dctr_weights(input_root, model_pt, output_root=None):
    input_root = Path(input_root)
    model_pt = Path(model_pt)

    if output_root is None:
        output_root = input_root.with_suffix("").as_posix() + "_weights.root"
    output_root = Path(output_root)

    print(f"[INFO] Applying DCTR to: {input_root}")
    print(f"[INFO] Model: {model_pt}")
    print(f"[INFO] Output: {output_root}")

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    # -------------------------
    # Load checkpoint (model + features + transformer blob)
    # -------------------------
    ckpt = torch.load(model_pt, map_location=device)
    features = ckpt["features"]
    state = ckpt["state_dict"]

    # Import from training script (must contain MLP + unpack_transformer)
    from refineSimulationToData import MLP, unpack_transformer

    model = MLP(in_dim=len(features)).to(device)
    model.load_state_dict(state)
    model.eval()

    if "transform" not in ckpt or "blob" not in ckpt["transform"]:
        raise RuntimeError("Checkpoint missing transform blob. Re-train and save with pack_transformer(ft).")

    ft = unpack_transformer(ckpt["transform"]["blob"])
    print("[INFO] Loaded transformer from checkpoint blob")

    # -------------------------
    # Read file, build X, transform, infer, write output
    # -------------------------
    with uproot.open(str(input_root)) as f:
        tree_name, tree = get_flat_tree(f, preferred=TREE_NAME)
        keys = set(tree.keys())
        n = tree.num_entries

        # load raw features (missing → zeros)
        feat_dict = {}
        for b in features:
            if b in keys:
                feat_dict[b] = np.asarray(tree[b].array(library="np"))
            else:
                feat_dict[b] = np.zeros(n, dtype="float32")

        X = stack_features(feat_dict, features, n)
        X = ft.transform(X)  # IMPORTANT: same as training
        Xt = torch.from_numpy(X).to(device)

        with torch.no_grad():
            logit = model(Xt).detach().cpu().numpy().astype("float32")

        C = sigmoid_np(logit).astype("float32")
        w = (C / np.maximum(1.0 - C, EPS)).astype("float32")
        w = np.clip(w, WEIGHT_CLIP[0], WEIGHT_CLIP[1]).astype("float32")

        # clone all branches and add new ones
        arrs = tree.arrays(library="ak")
        out = {k: np.asarray(arrs[k]) for k in arrs.fields}
        out["dctr_logit"] = logit
        out["dctr_C"] = C
        out["dctr_w"] = w

    with uproot.recreate(str(output_root)) as fout:
        fout[tree_name] = out

    print(f"[INFO] Wrote {output_root}")


# -------------------------
# CLI
# -------------------------
def load_runtime_config(path):
    cfg = {
        "inputs": inputs,
        "model": model_pt,
        "outputs": [],
    }
    if path:
        with open(path) as fp:
            cfg.update(json.load(fp))
    return cfg


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="", help="JSON DCTR-application config.")
    ap.add_argument("--input", action="append", default=[], help="Input ROOT file (repeatable).")
    ap.add_argument("--model", default="", help="Model checkpoint override.")
    args = ap.parse_args()

    cfg = load_runtime_config(args.config)
    run_inputs = args.input or cfg["inputs"]
    run_model = args.model or cfg["model"]
    outputs = cfg.get("outputs", [])
    for idx, f in enumerate(run_inputs):
        output = outputs[idx] if idx < len(outputs) else None
        apply_dctr_weights(f, run_model, output_root=output)

#!/usr/bin/env python3
import math
import re
from pathlib import Path
import argparse
import ROOT

# -------------------------
# ROOT style / global config
# -------------------------

"""
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
"""

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

ROOT.gStyle.SetPadGridX(1)
ROOT.gStyle.SetPadGridY(1)
ROOT.gStyle.SetGridColor(ROOT.kGray + 1)
ROOT.gStyle.SetGridStyle(3)
ROOT.gStyle.SetGridWidth(1)

SCORED_DIR = Path("skims")
BIG = SCORED_DIR / "bigchunks"
PLOTS_DIR = Path("plots")
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

# Baseline cut used in all plots (your hard-coded preference)
BASECUT = "PuppiMET_pt > 250"


# -------------------------
# CLI
# -------------------------
ap = argparse.ArgumentParser(description="Closure/dry-run plotter for skim outputs.")
ap.add_argument(
    "--anomalyName",
    default="nJetSelected",
    choices=["nJet", "nJetSelected", "anomalyScore"],
    help="Name of branch to treat as 'anomaly score' for now (can be nJetSelected).",
)
ap.add_argument(
    "--mode",
    choices=["closure"],
    default="closure",
    help="Currently only closure is wired (DY cleaned vs Z->NuNu).",
)
ap.add_argument(
    "--tag",
    default="",
    help="Extra tag appended to output filenames.",
)
ap.add_argument(
    "--weightBranch",
    #default="dctr_w",
    default="1",    
    help="Event weight branch name. Use '1' to force unweighted.",
)
ap.add_argument(
    "--refFile",
    default="Zto2Nu.root",
    help="Reference bigchunks file used as denominator in closure ratios.",
)
args = ap.parse_args()

ANOMALY_VAR = args.anomalyName
WEIGHT_BRANCH = args.weightBranch


# -------------------------
# Styling / utilities
# -------------------------
def style_hist(h, color, linestyle=1, linewidth=4):
    h.SetLineColor(color)
    h.SetLineStyle(linestyle)
    h.SetLineWidth(linewidth)

def scale_to_target(h, target):
    integ = h.Integral(0, h.GetNbinsX() + 1)
    if integ > 0:
        h.Scale(target / integ)

def safe_ratio(num, den, name):
    r = num.Clone(name)
    r.Reset("ICESM")
    r.SetDirectory(0)
    nb = den.GetNbinsX()
    for i in range(1, nb + 1):
        d = den.GetBinContent(i)
        n = num.GetBinContent(i)
        if d > 0:
            r.SetBinContent(i, n / d)
            en = num.GetBinError(i)
            ed = den.GetBinError(i)
            if n > 0:
                rel2 = (en / n) ** 2 + (ed / d) ** 2
                r.SetBinError(i, (n / d) * math.sqrt(rel2))
            else:
                r.SetBinError(i, 0.0)
        else:
            r.SetBinContent(i, 0.0)
            r.SetBinError(i, 0.0)
    return r

def sanitize_name(s):
    s = s.strip().replace("/", "_")
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", s)
    return s

def has_branch(t, bname):
    try:
        return bool(t.GetBranch(bname))
    except Exception:
        return False

def get_var_range(trees, var, fallback=(0.0, 1.0)):
    mins, maxs = [], []
    for t in trees:
        try:
            mn = float(t.GetMinimum(var))
            mx = float(t.GetMaximum(var))
            # keep things sane
            mx = min(2000.0, mx)
            if math.isfinite(mn) and math.isfinite(mx):
                mins.append(mn)
                maxs.append(mx)
        except Exception:
            pass
    if not mins or not maxs:
        return fallback

    xmin = min(mins)
    xmax = max(maxs)
    if xmin == xmax:
        dx = 1.0 if xmin == 0 else abs(xmin) * 0.1
        xmin -= dx
        xmax += dx
    return (xmin, xmax)

def make_frame(name, nbins, xmin, xmax, xtitle):
    fr = ROOT.TH1F(name, "", nbins, xmin, xmax)
    fr.SetDirectory(0)
    fr.SetStats(0)
    fr.SetTitle("")
    fr.GetXaxis().SetTitle(xtitle)
    fr.GetYaxis().SetTitle("Normalized")

    fr.GetXaxis().SetTitleSize(0.070)
    fr.GetYaxis().SetTitleSize(0.065)
    fr.GetXaxis().SetLabelSize(0.06)
    fr.GetYaxis().SetLabelSize(0.065)

    fr.GetXaxis().SetTitleOffset(0.97)
    fr.GetYaxis().SetTitleOffset(0.97)
    return fr

def make_ratio_frame(name, nbins, xmin, xmax, xtitle):
    fr = ROOT.TH1F(name, "", nbins, xmin, xmax)
    fr.SetDirectory(0)
    fr.SetStats(0)
    fr.SetTitle("")
    fr.GetXaxis().SetTitle(xtitle)
    fr.GetYaxis().SetTitle("#frac{Overlay}{Z#rightarrow#nu#nu}")

    fr.GetXaxis().SetTitleSize(0.14)
    fr.GetYaxis().SetTitleSize(0.14)
    fr.GetXaxis().SetLabelSize(0.14)
    fr.GetYaxis().SetLabelSize(0.14)

    fr.GetXaxis().SetTitleOffset(0.95)
    fr.GetYaxis().SetTitleOffset(0.39)
    fr.GetYaxis().SetNdivisions(505)
    return fr

def draw_hist(t, hname, expr, cut, nbins, xmin, xmax):
    """
    Robust PyROOT helper: let ROOT create+fill the histogram in gDirectory,
    then detach it so Python owns it.
    """
    # ROOT creates & fills histogram in gDirectory
    t.Draw(f"{expr}>>{hname}({nbins},{xmin},{xmax})", cut, "goff")
    h = ROOT.gDirectory.Get(hname)
    if not h:
        raise RuntimeError(f"[draw_hist] Could not retrieve histogram '{hname}' from gDirectory")
    h.Sumw2()
    h.SetDirectory(0)  # detach after filled
    return h



def draw_unity_line(xmin, xmax, keep_list=None):
    line = ROOT.TLine(xmin, 1.0, xmax, 1.0)
    line.SetLineWidth(1)
    line.SetLineStyle(ROOT.kDashed)
    line.SetLineColor(ROOT.kGray + 2)
    line.Draw()
    if keep_list is not None:
        keep_list.append(line)
    return line

def make_canvas_with_ratio(cname, ctitle, width=1000, height=900):
    c = ROOT.TCanvas(cname, ctitle, width, height)

    p1 = ROOT.TPad(f"{cname}_p1", "", 0.0, 0.30, 1.0, 1.0)
    p1.SetMargin(0.125, 0.05, 0.06, 0.07)
    p1.SetTicks(1, 1)
    p1.SetGridx(1)
    p1.SetGridy(1)

    p2 = ROOT.TPad(f"{cname}_p2", "", 0.0, 0.00, 1.0, 0.30)
    p2.SetMargin(0.125, 0.05, 0.35, 0.02)
    p2.SetTicks(1, 1)
    p2.SetGridx(1)
    p2.SetGridy(1)

    p1.Draw()
    p2.Draw()
    return c, p1, p2


# -------------------------
# I/O helpers
# -------------------------
def open_tree(path: Path):
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie():
        raise RuntimeError(f"Could not open {path}")
    t = f.Get("tEvent")
    if not t:
        raise RuntimeError(f"Could not find tEvent in {path}")
    print(f"[DBG] opened {path} tree={t.GetName()} entries={t.GetEntries()}")
    return f, t


def choose_weight_expr(t_ref):
    """Return weight expression string, gracefully falling back to unweighted."""
    if WEIGHT_BRANCH == "1":
        return "1"
    if has_branch(t_ref, WEIGHT_BRANCH):
        return WEIGHT_BRANCH
    print(f"[WARN] Reference tree missing weight branch '{WEIGHT_BRANCH}'. Running unweighted.")
    return "1"


# -------------------------
# Closure plotting
# -------------------------
def make_closure_plot_with_ratio(t_ref, overlays, var, plots_root, uniq_id):
    """
    t_ref: denominator (Z->NuNu)
    overlays: list of (label, tree, color, linestyle)
    var: branch to plot
    """
    kept_objs = []  # keep ratios / lines alive

    # Choose range/binning
    trees_for_ranges = [t_ref] + [t for (_, t, _, _) in overlays]

    if var.endswith("_dphi"):
        xmin, xmax = (-math.pi, math.pi)
        nbins = 48
    elif var.endswith("_eta"):
        xmin, xmax = (-2.6, 2.6)
        nbins = 50
    elif var in ("nJet", "nJetSelected"):
        xmin, xmax = get_var_range(trees_for_ranges, var, fallback=(0.0, 20.0))
        xmin, xmax = int(math.floor(xmin)), int(math.ceil(xmax))
        nbins = max(1, int(xmax - xmin))
        # nice looking integer bins
        xmin -= 0.5
        xmax += 0.5
    elif var == "anomalyScore":
        # if/when your real score comes in, tune this
        xmin, xmax = 0.0, 1.0
        nbins = 40
    else:
        xmin, xmax = get_var_range(trees_for_ranges, var, fallback=(0.0, 1.0))
        nbins = 50
        # pad a bit
        dx = xmax - xmin
        xmin -= 0.05 * dx
        xmax += 0.05 * dx

    # Unique tag to avoid ROOT name collisions
    tag = f"{sanitize_name(var)}_{uniq_id}"
    out_tag = f"{sanitize_name(var)}{('_'+sanitize_name(args.tag)) if args.tag else ''}"

    wexpr = choose_weight_expr(t_ref)
    cut = f"({BASECUT})*({wexpr})"
    
    def H(name):
        # IMPORTANT: keep it in gDirectory while filling via TTree::Draw
        h = ROOT.TH1F(name, "", nbins, xmin, xmax)
        h.Sumw2()
        return h
    
    # Make sure we're in a valid directory for histogram lookup/creation
    ROOT.gROOT.cd()
    
    # Reference (denominator): Z→νν
    h_ref = H(f"h_ref_{tag}")
    style_hist(h_ref, ROOT.kBlue, 1, linewidth=6)
    
    # Fill (this will now fill *this* h_ref object)
    t_ref.Draw(f"{var}>>{h_ref.GetName()}", cut, "goff")
    
    # Detach AFTER filling so it survives even if directory changes
    h_ref.SetDirectory(0)
    
    print(f"[DBG] {var}: entries={h_ref.GetEntries():.0f} "
          f"integral={h_ref.Integral(0, h_ref.GetNbinsX()+1):.3g} "
          f"uflow={h_ref.GetBinContent(0):.3g} "
          f"oflow={h_ref.GetBinContent(h_ref.GetNbinsX()+1):.3g}")


    # Overlays (DY cleaned, etc.)
    h_ovs = []
    for i, (lab, t, col, ls) in enumerate(overlays):
        h = H(f"h_ov_{i}_{tag}")
        t.Draw(f"{var}>>{h.GetName()}", cut, "goff")
        h.SetDirectory(0)  # detach AFTER fill
        style_hist(h, col, ls, linewidth=6)
        h_ovs.append((lab, h, col, ls))





    # Normalize overlays to reference yield (closure-style)
    ref_yield = h_ref.Integral(0, h_ref.GetNbinsX() + 1)
    for (_, h, _, _) in h_ovs:
        scale_to_target(h, ref_yield)

    # Canvas
    cname = f"c_closure_{tag}"
    c, p1, p2 = make_canvas_with_ratio(cname, f"{var} closure", 1000, 900)

    # --- Top pad
    p1.cd()
    p1.SetLogy()

    top_hists = [h_ref] + [h for (_, h, _, _) in h_ovs]
    ymax = max(h.GetMaximum() for h in top_hists) * 2.0
    if ymax <= 0:
        ymax = 1.0

    frame = make_frame(f"frame_{tag}", nbins, xmin, xmax, var)
    frame.SetMaximum(ymax)
    frame.Draw("AXIS")
    kept_objs.append(frame)

    # Draw overlays then ref on top
    for (_, h, _, _) in h_ovs:
        h.Draw("HIST SAME")
    h_ref.Draw("HIST SAME")

    leg = ROOT.TLegend(0.18, 0.72, 0.70, 0.92)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.04)
    leg.AddEntry(h_ref, "Z#rightarrow#nu#nu (MC) [ref]", "l")
    for (lab, h, _, _) in h_ovs:
        leg.AddEntry(h, lab, "l")
    leg.Draw()
    kept_objs.append(leg)

    # --- Bottom ratio
    p2.cd()
    p2.SetLogy(False)

    rframe = make_ratio_frame(f"rframe_{tag}", nbins, xmin, xmax, var)
    rframe.SetMinimum(0.01)
    rframe.SetMaximum(1.99)
    rframe.Draw("AXIS")
    kept_objs.append(rframe)

    ratios = []
    for i, (lab, h, col, ls) in enumerate(h_ovs):
        r = safe_ratio(h, h_ref, f"r_{i}_{tag}")
        style_hist(r, col, ls, linewidth=6)
        r.Draw("HIST SAME")
        ratios.append(r)
    kept_objs.extend(ratios)

    draw_unity_line(xmin, xmax, kept_objs)

    c.Update()

    out_png = str(PLOTS_DIR / f"closure_{out_tag}.png")
    c.SaveAs(out_png)
    print(f"[INFO] Saved {out_png}")

    if plots_root:
        plots_root.cd()
        h_ref.Write()
        c.Write(f"closure_{tag}")

    # Keep canvas alive until written
    kept_objs.append(c)
    return kept_objs


# -------------------------
# Main execution
# -------------------------
def run_closure_mode():
    # Reference Z->NuNu
    ref_path = BIG / args.refFile
    f_ref, t_ref = open_tree(ref_path)

    # Overlays: cleaned DY
    overlays = [
        ("DY#rightarrow#it{ll} #mu-cleaned (MC)", BIG / "DYto2L_muCleaned.root", ROOT.kBlack, 1),
        ("DY#rightarrow#it{ll} e-cleaned (MC)",  BIG / "DYto2L_elCleaned.root", ROOT.kMagenta + 1, 1),
    ]

    overlay_trees = []
    open_files = [f_ref]  # keep ROOT files alive
    for lab, p, col, ls in overlays:
        f, t = open_tree(p)
        open_files.append(f)
        overlay_trees.append((lab, t, col, ls))

    plots_root = ROOT.TFile(str(PLOTS_DIR / "plots.root"), "RECREATE")

    vars_to_plot = [
        "PuppiMET_pt",
        "MHT_pt",
        "HT",
        "nJetSelected",
        ANOMALY_VAR,   # your "anomaly variable" placeholder
        "Jet1_pt",
        "Jet1_eta",
        "Jet1_dphi",
        "Jet2_pt",
        "Jet2_eta",
        "Jet2_dphi",
        "Jet3_pt",
        "Jet3_eta",
        "Jet3_dphi",
        "Jet4_pt",
        "Jet4_eta",
        "Jet4_dphi",                        
    ]

    # Keep ROOT objects alive across the run
    kept_all = []
    for i, v in enumerate(vars_to_plot):
        kept_all.extend(make_closure_plot_with_ratio(t_ref, overlay_trees, v, plots_root, uniq_id=f"{i:03d}"))

    plots_root.Close()
    print(f"[INFO] Saved canvases to {PLOTS_DIR/'plots.root'}")

    # prevent GC (PyROOT)
    _ = kept_all
    _ = open_files


def main():
    if args.mode == "closure":
        run_closure_mode()
        return
    raise RuntimeError("Only --mode closure is implemented right now.")


if __name__ == "__main__":
    main()

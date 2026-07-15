#!/usr/bin/env bash
set -euo pipefail

# Prepare an lxplus-ready bundle; run the xrdcp step from lxplus after making a proxy.
FILELIST="filelists/met_filter_failures_2024_3p125pct.txt"
GOLDEN_JSON="certification/Cert_Collisions2024_378981_386951_Golden.json"
BUNDLE_DIR="tmp_codex/lxplus_3p125pct2024_bundle"

if [[ ! -s "$FILELIST" ]]; then
  bash commands.sh met_filters_3p125_build
fi

mkdir -p "$BUNDLE_DIR"
cp "$FILELIST" "$BUNDLE_DIR/original_xrootd_filelist.txt"
cp "$GOLDEN_JSON" "$BUNDLE_DIR/Cert_Collisions2024_378981_386951_Golden.json"
cp met_filter_starter/make_met_filter_hists.py "$BUNDLE_DIR/"
cp met_filter_starter/plot_met_filters.py "$BUNDLE_DIR/"
cp met_filter_starter/run_xrdcp_to_eos.sh "$BUNDLE_DIR/"
chmod +x "$BUNDLE_DIR"/*.py "$BUNDLE_DIR"/*.sh

cat > "$BUNDLE_DIR/README.txt" <<'EOF'
Run this persistent transfer bundle on lxplus:

  cd /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/transfer_3p125pct2024
  voms-proxy-init -voms cms
  nohup bash run_xrdcp_to_eos.sh > xrdcp_3p125pct2024_$(date +%Y%m%d_%H%M%S).log 2>&1 &
  tail -f xrdcp_3p125pct2024_*.log
  cd /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/code
  python3 make_met_filter_hists.py
  python3 plot_met_filters.py met_filter_hists.root

The event-loop script is intentionally PyROOT-based and self-contained for teaching.
EOF

echo "[DONE] Prepared lxplus bundle under $BUNDLE_DIR"
echo "[INFO] Copy it from a machine that can see both sides, for example:"
echo "       rsync -av $BUNDLE_DIR/ sbein@lxplus.cern.ch:/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/transfer_3p125pct2024/"
echo "[INFO] Then ssh to lxplus, make a CMS proxy, and run:"
echo "       cd /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/transfer_3p125pct2024 && nohup bash run_xrdcp_to_eos.sh > xrdcp_3p125pct2024_\$(date +%Y%m%d_%H%M%S).log 2>&1 &"

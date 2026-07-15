#!/usr/bin/env bash
set -euo pipefail

# Persistent EOS destinations for the 3.125% 2024 JetMET file slice.
EOS_BASE="/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly"
EOS_DIR="$EOS_BASE/Samples/3p125pct2024"
CODE_DIR="$EOS_BASE/code"
INPUT_LIST="original_xrootd_filelist.txt"
EOS_FILELIST="eos_filelist.txt"
FAILED_LIST="failed_xrdcp_files.txt"
GOLDEN_JSON="Cert_Collisions2024_378981_386951_Golden.json"

# Basic guardrails before a long transfer.
if [[ ! -s "$INPUT_LIST" ]]; then
  echo "[ERROR] Missing $INPUT_LIST" >&2
  exit 1
fi
if [[ -z "${X509_USER_PROXY:-}" && ! -r "/tmp/x509up_u$(id -u)" ]]; then
  echo "[WARN] No obvious proxy found. Run voms-proxy-init -voms cms before copying." >&2
fi

# Check whether an existing output is a readable NanoAOD ROOT file.
is_good_root_file() {
  python3 - "$1" <<'PY'
import sys
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
path = sys.argv[1]
root_file = ROOT.TFile.Open(path)
ok = bool(root_file and not root_file.IsZombie() and not root_file.TestBit(ROOT.TFile.kRecovered) and root_file.Get("Events"))
if root_file:
    root_file.Close()
sys.exit(0 if ok else 1)
PY
}

# Make the EOS areas and copy the teaching scripts into the shared code folder.
mkdir -p "$EOS_DIR" "$CODE_DIR"
cp make_met_filter_hists.py plot_met_filters.py "$CODE_DIR/"
if [[ -s "$GOLDEN_JSON" ]]; then
  cp "$GOLDEN_JSON" "$EOS_DIR/"
fi

# Copy each selected file with a stable local name and write the EOS file list.
: > "$EOS_FILELIST"
: > "$FAILED_LIST"
index=0
copied=0
skipped=0
failed=0
while IFS= read -r src; do
  [[ -z "$src" || "$src" =~ ^# ]] && continue
  dest_name="$(printf "dm2024_%05d_%s" "$index" "$(basename "$src")")"
  dest="$EOS_DIR/$dest_name"
  if [[ -s "$dest" ]] && is_good_root_file "$dest"; then
    echo "[SKIP] $dest"
    skipped=$((skipped + 1))
    echo "$dest" >> "$EOS_FILELIST"
  else
    if [[ -e "$dest" ]]; then
      echo "[WARN] Existing output is incomplete or unreadable; replacing $dest"
      rm -f "$dest"
    fi
    echo "[COPY] $src -> $dest"
    if ! xrdcp -f "$src" "$dest"; then
      echo "[WARN] xrdcp failed; will continue and retry this file later: $src" >&2
      printf "%05d %s %s\n" "$index" "$src" "$dest" >> "$FAILED_LIST"
      failed=$((failed + 1))
      rm -f "$dest"
      index=$((index + 1))
      continue
    fi
    if is_good_root_file "$dest"; then
      copied=$((copied + 1))
      echo "$dest" >> "$EOS_FILELIST"
    else
      echo "[ERROR] Copied file failed validation: $dest" >&2
      printf "%05d %s %s\n" "$index" "$src" "$dest" >> "$FAILED_LIST"
      failed=$((failed + 1))
      rm -f "$dest"
    fi
  fi
  index=$((index + 1))
done < "$INPUT_LIST"

# Publish the final file list inside the same EOS folder.
cp "$EOS_FILELIST" "$EOS_DIR/eos_filelist.txt"
cp "$INPUT_LIST" "$EOS_DIR/original_xrootd_filelist.txt"
cp "$FAILED_LIST" "$EOS_DIR/failed_xrdcp_files.txt"
echo "[DONE] Checked $index intended file(s) under $EOS_DIR"
echo "[SUMMARY] skipped_good=$skipped copied_now=$copied failed_now=$failed listed_good=$(wc -l < "$EOS_FILELIST")"
echo "[DONE] Teaching scripts are under $CODE_DIR"
if [[ "$failed" -gt 0 ]]; then
  echo "[WARN] Some files failed this pass. Retry with the same command; see $FAILED_LIST"
  exit 1
fi

#!/usr/bin/env bash
set -euo pipefail

# Submit one histogram-making job per copied ROOT file.
base="/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly"
code="$base/code"
filelist="$base/Samples/3p125pct2024/eos_filelist.txt"
argfile="$code/condor_args_3p125pct2024.txt"

mkdir -p "$base/hists_3p125pct2024" "$base/condor_logs_3p125pct2024"
if [[ ! -s "$filelist" ]]; then
  echo "[ERROR] Missing $filelist; finish run_xrdcp_to_eos.sh first." >&2
  exit 1
fi

: > "$argfile"
index=0
while IFS= read -r input_file; do
  [[ -z "$input_file" || "$input_file" =~ ^# ]] && continue
  printf "%s %05d\n" "$input_file" "$index" >> "$argfile"
  index=$((index + 1))
done < "$filelist"

echo "[INFO] Wrote $index job argument(s) to $argfile"
echo "[INFO] Submitting Condor jobs with $code/met_filter_hists.jdl"
condor_submit "$code/met_filter_hists.jdl"

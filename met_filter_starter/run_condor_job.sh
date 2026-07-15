#!/usr/bin/env bash
set -euo pipefail

# Condor wrapper: run one ROOT input file and copy outputs back to EOS.
input_file="$1"
job_index="$2"
workdir="/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/code"
outdir="/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/hists_3p125pct2024"

mkdir -p "$outdir"
cd "$workdir"

outroot="$outdir/met_filter_hists_${job_index}.root"
outjson="$outdir/met_filter_hists_${job_index}.json"
python3 make_met_filter_hists.py \
  --inputFile "$input_file" \
  --outputRoot "$outroot" \
  --outputJson "$outjson"

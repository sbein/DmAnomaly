#!/usr/bin/env bash
set -euo pipefail

LIST_BASE="${LIST_BASE:-/afs/cern.ch/work/s/sbein/HighMetAnalysis/CMSSW_16_1_1/src/DmAnomaly/filelists/mc_nanoaod_2024}"
OUT_BASE="${OUT_BASE:-/eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/Samples/MC2024_DY_ZNuNu_first20}"
DRY_RUN="${DRY_RUN:-0}"

for group in dy znunu; do
  for list in "${LIST_BASE}/first20/${group}/"*.txt; do
    sample="$(basename "${list}" .txt)"
    dest="${OUT_BASE}/${group}/${sample}"
    mkdir -p "${dest}"
    echo "[INFO] ${group}/${sample} -> ${dest}"
    n=0
    while IFS= read -r url; do
      [ -n "${url}" ] || continue
      target="${dest}/$(basename "${url}")"
      if [ -s "${target}" ]; then
        echo "  [SKIP] $(basename "${target}")"
        continue
      fi
      echo "  [COPY] ${url}"
      if [ "${DRY_RUN}" != "1" ]; then
        xrdcp -f "${url}" "${target}"
      fi
      n=$((n + 1))
    done < "${list}"
    echo "[DONE] ${group}/${sample}: considered ${n} missing file(s)"
  done
done

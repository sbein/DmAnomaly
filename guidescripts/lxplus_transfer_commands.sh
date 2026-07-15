#!/usr/bin/env bash
# Run from the DESY NAF source area when you want to copy heavy products to lxplus.

set -euo pipefail

cd /data/dust/user/beinsam/DarkMatterAnomaly/CMSSW_15_0_16/src

LXPLUS_BASE="sbein@lxplus.cern.ch:/afs/cern.ch/work/s/sbein/HighMetAnalysis/CMSSW_16_1_1/src/DmAnomaly"

rsync -av --progress skims/bigchunks/ "${LXPLUS_BASE}/skims/bigchunks/"
rsync -av --progress training_samples/ "${LXPLUS_BASE}/training_samples/"
rsync -av --progress plots/ "${LXPLUS_BASE}/plots/"
rsync -av --progress filelists/ "${LXPLUS_BASE}/filelists/"

# Optional web snapshot copy.
rsync -av --progress /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ sbein@lxplus.cern.ch:/eos/user/s/sbein/www/DarkMatterAnomaly/

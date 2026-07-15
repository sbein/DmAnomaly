#!/usr/bin/env bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
set -euo pipefail

normal_proxy="/afs/desy.de/user/${USER:0:1}/${USER}/k5-ca-proxy.pem"
if [[ -r "$normal_proxy" ]]; then
  export X509_USER_PROXY="$normal_proxy"
  echo "[INFO] Using X509_USER_PROXY=$X509_USER_PROXY"
elif [[ -n "${X509_USER_PROXY:-}" && ! -r "$X509_USER_PROXY" ]]; then
  echo "[WARN] X509_USER_PROXY is set but unreadable: $X509_USER_PROXY"
  unset X509_USER_PROXY
fi

# 1. Submit the DY proxy scan skims. Wait for Condor to finish before merging.
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f075dr040 --requestMemory 4096 --dyJetDrKill 0.40 --dyJetLeptonFractionMin 0.75 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f056dr043 --requestMemory 4096 --dyJetDrKill 0.43 --dyJetLeptonFractionMin 0.56 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f075dr046 --requestMemory 4096 --dyJetDrKill 0.46 --dyJetLeptonFractionMin 0.75 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f060dr033 --requestMemory 4096 --dyJetDrKill 0.33 --dyJetLeptonFractionMin 0.60 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f077dr035 --requestMemory 4096 --dyJetDrKill 0.35 --dyJetLeptonFractionMin 0.77 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f071dr037 --requestMemory 4096 --dyJetDrKill 0.37 --dyJetLeptonFractionMin 0.71 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f062dr037 --requestMemory 4096 --dyJetDrKill 0.37 --dyJetLeptonFractionMin 0.62 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f073dr044 --requestMemory 4096 --dyJetDrKill 0.44 --dyJetLeptonFractionMin 0.73 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f064dr041 --requestMemory 4096 --dyJetDrKill 0.41 --dyJetLeptonFractionMin 0.64 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f076dr044 --requestMemory 4096 --dyJetDrKill 0.44 --dyJetLeptonFractionMin 0.76 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f077dr033 --requestMemory 4096 --dyJetDrKill 0.33 --dyJetLeptonFractionMin 0.77 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f060dr037 --requestMemory 4096 --dyJetDrKill 0.37 --dyJetLeptonFractionMin 0.60 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f052dr046 --requestMemory 4096 --dyJetDrKill 0.46 --dyJetLeptonFractionMin 0.52 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f064dr039 --requestMemory 4096 --dyJetDrKill 0.39 --dyJetLeptonFractionMin 0.64 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f075dr043 --requestMemory 4096 --dyJetDrKill 0.43 --dyJetLeptonFractionMin 0.75 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f071dr044 --requestMemory 4096 --dyJetDrKill 0.44 --dyJetLeptonFractionMin 0.71 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f051dr044 --requestMemory 4096 --dyJetDrKill 0.44 --dyJetLeptonFractionMin 0.51 --reuseFilelistsFromBase skims_zllscan/f075dr040
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 30 --outBase skims_zllscan_lowfrac/f078dr042 --requestMemory 4096 --dyJetDrKill 0.42 --dyJetLeptonFractionMin 0.78 --reuseFilelistsFromBase skims_zllscan/f075dr040

# 2. After the scan skims finish, merge each flavor.
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f075dr040
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f056dr043
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f075dr046
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f060dr033
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f077dr035
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f071dr037
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f062dr037
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f073dr044
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f064dr041
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f076dr044
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f077dr033
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f060dr037
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f052dr046
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f064dr039
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f075dr043
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f071dr044
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f051dr044
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan_lowfrac/f078dr042

# 3. Draw the cleaned-DY closure plots for each flavor.
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f075dr040.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f056dr043.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f075dr046.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f060dr033.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f077dr035.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f071dr037.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f062dr037.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f073dr044.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f064dr041.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f076dr044.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f077dr033.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f060dr037.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f052dr046.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f064dr039.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f075dr043.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f071dr044.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f051dr044.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f078dr042.json

# 4. Publish into /DarkMatterAnomaly/ZllCleanScan_2024/<flavor>/.
python3 tools/publish_plots.py --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f075dr040.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f056dr043.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f075dr046.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f060dr033.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f077dr035.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f071dr037.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f062dr037.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f073dr044.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f064dr041.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f076dr044.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f077dr033.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f060dr037.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f052dr046.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f064dr039.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f075dr043.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f071dr044.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f051dr044.json --config configs/zll_cleaning_scan_lowfrac/zll_cleaning_closure_f078dr042.json --clean --whiphtml /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py --refreshIndexRoot /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly --dirIndexer /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py --indexTemplate /afs/desy.de/user/b/beinsam/www/templates/default.html

#!/usr/bin/env bash
set -euo pipefail
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh

# 1. Submit the DY proxy scan skims. Wait for Condor to finish before merging.
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f075dr040 --requestMemory 4096 --dyJetDrKill 0.40 --dyJetLeptonFractionMin 0.75
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f093dr034 --requestMemory 4096 --dyJetDrKill 0.34 --dyJetLeptonFractionMin 0.93
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f098dr037 --requestMemory 4096 --dyJetDrKill 0.37 --dyJetLeptonFractionMin 0.98
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f076dr033 --requestMemory 4096 --dyJetDrKill 0.33 --dyJetLeptonFractionMin 0.76
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f057dr035 --requestMemory 4096 --dyJetDrKill 0.35 --dyJetLeptonFractionMin 0.57
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f097dr041 --requestMemory 4096 --dyJetDrKill 0.41 --dyJetLeptonFractionMin 0.97
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f056dr044 --requestMemory 4096 --dyJetDrKill 0.44 --dyJetLeptonFractionMin 0.56
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f051dr032 --requestMemory 4096 --dyJetDrKill 0.32 --dyJetLeptonFractionMin 0.51
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f092dr040 --requestMemory 4096 --dyJetDrKill 0.40 --dyJetLeptonFractionMin 0.92
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10 --outBase skims_zllscan/f069dr045 --requestMemory 4096 --dyJetDrKill 0.45 --dyJetLeptonFractionMin 0.69

# 2. After the scan skims finish, merge each flavor.
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f075dr040
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f093dr034
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f098dr037
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f076dr033
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f057dr035
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f097dr041
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f056dr044
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f051dr032
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f092dr040
python3 tools/mergechunks.py --year 2024 --skimBase skims_zllscan/f069dr045

# 3. Draw the cleaned-DY closure plots for each flavor.
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f075dr040.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f093dr034.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f098dr037.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f076dr033.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f057dr035.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f097dr041.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f056dr044.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f051dr032.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f092dr040.json
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f069dr045.json

# 4. Publish into /DarkMatterAnomaly/ZllCleanScan_2024/<flavor>/.
python3 tools/publish_plots.py --config configs/zll_cleaning_scan/zll_cleaning_closure_f075dr040.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f093dr034.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f098dr037.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f076dr033.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f057dr035.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f097dr041.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f056dr044.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f051dr032.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f092dr040.json --config configs/zll_cleaning_scan/zll_cleaning_closure_f069dr045.json --clean --whiphtml /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py --refreshIndexRoot /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly --dirIndexer /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py --indexTemplate /afs/desy.de/user/b/beinsam/www/templates/default.html

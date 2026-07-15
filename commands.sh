#!/usr/bin/env bash
set -eo pipefail

# Breadcrumb runbook for DarkMatterAnomaly operations.
# Usage examples:
#   bash commands.sh zll_score_nominal
#   bash commands.sh zll_diagnose_bins
#   bash commands.sh zll_cutstage_submit
#   bash commands.sh zll_cutstage_status
#   bash commands.sh zll_cutstage_plot
#   bash commands.sh zll_closure_full_loosemu
#   bash commands.sh zll_export_closure_trees
#   bash commands.sh zll_score_scan1
#   bash commands.sh zll_plan_lowfrac_scan
#   bash commands.sh zll_submit_lowfrac_scan
#   bash commands.sh zll_proxy_status
#   bash commands.sh zll_test_lowfrac_xrootd
#   bash commands.sh zll_condor_lowfrac_scan
#   bash commands.sh zll_badchunks_lowfrac_scan
#   bash commands.sh zll_retry_lowfrac_badchunks
#   bash commands.sh zll_check_lowfrac_scan
#   bash commands.sh zll_after_submit_lowfrac_scan
#   bash commands.sh met_filters_3p125_all
#   bash commands.sh met_filters_3p125_screen
#   bash commands.sh publish_met_filters_3p125
#   bash commands.sh copy_3p125_to_eos
#   bash commands.sh met_filters_50_all
#   bash commands.sh publish_met_filters_50
#   bash commands.sh met_filters_cleanup_stage
#
# Codex 2026-06-13 zll-cleaning follow-up:
#   STARTED with: zll_score_scan1
#   CONTINUED with: zll_plan_lowfrac_scan
#   Run genprox if needed, then zll_proxy_status and zll_test_lowfrac_xrootd before submitting.
#   CONTINUE with: zll_submit_lowfrac_scan
#   STOP after zll_submit_lowfrac_scan unless Condor has finished; then run zll_check_lowfrac_scan.
#   If the check reports incomplete_inputs/input_failures, run zll_retry_lowfrac_badchunks and check again.
#   ONLY if zll_check_lowfrac_scan is clean, run zll_after_submit_lowfrac_scan.
#
# Codex 2026-06-23 zll-cleaning closure diagnosis:
#   zll_score_nominal uses PyROOT instead of uproot, so it works on the large
#   merged Z->nunu ROOT file. It checks genBosonPt before blaming jet cleaning.

source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
set -u

ensure_cms_proxy() {
  local normal_proxy="/afs/desy.de/user/${USER:0:1}/${USER}/k5-ca-proxy.pem"
  local tmp_proxy="/tmp/x509up_u$(id -u)"

  if [[ -r "$normal_proxy" ]]; then
    export X509_USER_PROXY="$normal_proxy"
  elif [[ -n "${X509_USER_PROXY:-}" && -r "$X509_USER_PROXY" ]]; then
    :
  elif [[ -r "$tmp_proxy" ]]; then
    export X509_USER_PROXY="$tmp_proxy"
  else
    if [[ -n "${X509_USER_PROXY:-}" && ! -r "$X509_USER_PROXY" ]]; then
      echo "[WARN] X509_USER_PROXY is set but unreadable: $X509_USER_PROXY" >&2
    fi
    echo "[WARN] No readable CMS proxy found. Run genprox, then retry." >&2
    unset X509_USER_PROXY || true
    return 1
  fi

  echo "[INFO] Using X509_USER_PROXY=$X509_USER_PROXY"
}

ensure_cms_proxy || true

case "${1:-}" in
  zll_proxy_status)
    ensure_cms_proxy
    voms-proxy-info -all
    ;;

  zll_score_nominal)
    python3 tools/score_zll_closure_pyroot.py \
      --config configs/zll_cleaning_closure_2024.json \
      --output scan_summaries/zll_closure_nominal_pyroot_scores.csv \
      --only genBosonPt \
      --only genBinVar \
      --only hardMET_pt \
      --only recoil_pt \
      --only HT \
      --only nJetSelected \
      --only Jet1_pt \
      --only Jet3_eta
    ;;

  zll_diagnose_bins)
    python3 tools/diagnose_zll_closure_bins.py \
      --skimBase skims \
      --outPerBinCsv scan_summaries/zll_closure_per_vpt_bin.csv \
      --outOracleCsv scan_summaries/zll_closure_oracle_vpt_tf.csv
    ;;

  zll_cutstage_submit)
    ensure_cms_proxy
    python3 tools/submit_skim_condor.py --filesPerJob 1 --maxFiles 3 --requestMemory 4096 --redirector root://pubxrootd.hep.wisc.edu:1094/ --region sr0l --configDir configs --era 2024 --outBase skims/cutstage_diag --diagnosticKeepAll "/Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
    python3 tools/submit_skim_condor.py --filesPerJob 1 --maxFiles 3 --requestMemory 4096 --redirector root://pubxrootd.hep.wisc.edu:1094/ --region cr2l_mumu --configDir configs --era 2024 --outBase skims/cutstage_diag --diagnosticKeepAll "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
    python3 tools/submit_skim_condor.py --filesPerJob 1 --maxFiles 3 --requestMemory 4096 --redirector root://pubxrootd.hep.wisc.edu:1094/ --region sr0l --configDir configs --era 2024 --outBase skims/cutstage_diag --diagnosticKeepAll "/Zto2Nu-2Jets_Bin-2J-PTNuNu-400to600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
    python3 tools/submit_skim_condor.py --filesPerJob 1 --maxFiles 3 --requestMemory 4096 --redirector root://pubxrootd.hep.wisc.edu:1094/ --region cr2l_mumu --configDir configs --era 2024 --outBase skims/cutstage_diag --diagnosticKeepAll "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-400to600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
    python3 tools/submit_skim_condor.py --filesPerJob 1 --maxFiles 3 --requestMemory 4096 --redirector root://pubxrootd.hep.wisc.edu:1094/ --region sr0l --configDir configs --era 2024 --outBase skims/cutstage_diag --diagnosticKeepAll "/Zto2Nu-2Jets_Bin-2J-PTNuNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
    python3 tools/submit_skim_condor.py --filesPerJob 1 --maxFiles 3 --requestMemory 4096 --redirector root://pubxrootd.hep.wisc.edu:1094/ --region cr2l_mumu --configDir configs --era 2024 --outBase skims/cutstage_diag --diagnosticKeepAll "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
    ;;

  zll_cutstage_status)
    echo "[INFO] Condor jobs with skims/cutstage_diag in their arguments:"
    condor_q "$USER" -af ClusterId ProcId JobStatus HoldReason Args | awk '$0 ~ /skims\/cutstage_diag/ {print $1, $2, $3, $4}' | sort | head -80 || true
    echo
    echo "[INFO] Produced diagnostic skim ROOT files by sample/bin:"
    total=0
    for d in skims/cutstage_diag/smallchunks/*200to400* skims/cutstage_diag/smallchunks/*400to600* skims/cutstage_diag/smallchunks/*PTNuNu-600_* skims/cutstage_diag/smallchunks/*PTLL-600_*; do
      [[ -d "$d" ]] || continue
      n=$(find "$d" -maxdepth 1 -name 'skim_*.root' | wc -l)
      total=$((total + n))
      echo "  $n / 3  $d"
      missing=()
      for idx in 00000 00001 00002; do
        [[ -f "$d/skim_${idx}.root" ]] || missing+=("skim_${idx}.root")
      done
      if [[ ${#missing[@]} -gt 0 ]]; then
        echo "       missing: ${missing[*]}"
      fi
    done
    echo "[INFO] Total diagnostic skim ROOT files: $total / 18"
    ;;

  zll_cutstage_plot)
    python3 tools/plot_zll_cutstage_vpt.py --binLabels 200to400,400to600,600 --skimBase skims/cutstage_diag --publish
    python3 tools/plot_zll_cutstage_kinematics.py --binLabels 200to400,400to600,600 --skimBase skims/cutstage_diag --publish
    python /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly -r -t /afs/desy.de/user/b/beinsam/www/templates/default.html
    python /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py "/afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCutStageVpt_2024_stitched/*.png"
    for stage_dir in /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCutStageKinematics_2024_stitched/*; do
      [[ -d "$stage_dir" ]] || continue
      python /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py "$stage_dir/*.png"
    done
    ;;

  zll_closure_full_loosemu)
    python3 tools/mergechunks.py \
      --year 2024 \
      --skimBase skims \
      --skipData \
      --onlyTagRegex '^(DYto2L-.*__cr2l_mumu|Zto2Nu-.*__sr0l)$'
    python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_closure_2024.json
    python3 tools/publish_plots.py \
      --config configs/zll_cleaning_closure_2024.json \
      --tag flav1loosemu \
      --clean \
      --whiphtml /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py \
      --refreshIndexRoot /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly \
      --dirIndexer /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py \
      --indexTemplate /afs/desy.de/user/b/beinsam/www/templates/default.html
    ;;

  zll_export_closure_trees)
    python3 tools/export_zll_closure_trees.py \
      --config configs/zll_cleaning_closure_2024.json \
      --output training_samples/zll_closure_inputs_2024_flav1loosemu.root \
      --stepSize "250 MB"
    ;;

  zll_score_scan1)
    python3 tools/score_zll_cleaning_scan.py \
      --configDir configs/zll_cleaning_scan \
      --outCsv scan_summaries/zll_cleaning_scan_scan1_scores.csv \
      --scoreVariables hardMET_pt,HT,nJetSelected,Jet3_eta,Jet4_eta
    ;;

  zll_plan_lowfrac_scan)
    python3 tools/run_zll_cleaning_scan.py \
      --step plan \
      --nPoints 18 \
      --seed 26101 \
      --fracMin 0.50 \
      --fracMax 0.82 \
      --drMin 0.30 \
      --drMax 0.48 \
      --filesPerJob 30 \
      --configOutDir configs/zll_cleaning_scan_lowfrac \
      --commandScript guidescripts/zll_cleaning_scan_lowfrac_commands.sh \
      --skimBase skims_zllscan_lowfrac \
      --plotBase plots_zll_cleaning_scan_lowfrac/2024 \
      --webBase /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCleanScan_2024_lowfrac \
      --reuseFilelistsFromBase skims_zllscan/f075dr040
    ;;

  zll_submit_lowfrac_scan)
    ensure_cms_proxy
    python3 tools/run_zll_cleaning_scan.py \
      --step submit \
      --nPoints 18 \
      --seed 26101 \
      --fracMin 0.50 \
      --fracMax 0.82 \
      --drMin 0.30 \
      --drMax 0.48 \
      --filesPerJob 30 \
      --configOutDir configs/zll_cleaning_scan_lowfrac \
      --commandScript guidescripts/zll_cleaning_scan_lowfrac_commands.sh \
      --skimBase skims_zllscan_lowfrac \
      --plotBase plots_zll_cleaning_scan_lowfrac/2024 \
      --webBase /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCleanScan_2024_lowfrac \
      --reuseFilelistsFromBase skims_zllscan/f075dr040
    ;;

  zll_test_lowfrac_xrootd)
    ensure_cms_proxy
    mkdir -p tmp_codex
    head -1 skims_zllscan_lowfrac/f075dr040/filelists/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-100to200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8_RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2_NANOAODSIM__cr2l_mumu/job_00000.txt > tmp_codex/one_dy_file.txt
    python3 tools/skim_dataset.py \
      --inputList tmp_codex/one_dy_file.txt \
      --outFile tmp_codex/test_one_dy.root \
      --region cr2l_mumu \
      --configDir configs \
      --era 2024 \
      --xsec 50.601 \
      --doDYClean \
      --dyLepton mu \
      --dyJetDrKill 0.40 \
      --dyJetLeptonFractionMin 0.75
    ;;

  zll_status_lowfrac_scan)
    python3 tools/run_zll_cleaning_scan.py \
      --step status \
      --nPoints 18 \
      --seed 26101 \
      --fracMin 0.50 \
      --fracMax 0.82 \
      --drMin 0.30 \
      --drMax 0.48 \
      --filesPerJob 30 \
      --configOutDir configs/zll_cleaning_scan_lowfrac \
      --commandScript guidescripts/zll_cleaning_scan_lowfrac_commands.sh \
      --skimBase skims_zllscan_lowfrac \
      --plotBase plots_zll_cleaning_scan_lowfrac/2024 \
      --webBase /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCleanScan_2024_lowfrac \
      --reuseFilelistsFromBase skims_zllscan/f075dr040
    ;;

  zll_condor_lowfrac_scan)
    target_constraint='Owner == "'$USER'" && (regexp("skims_zllscan_lowfrac|retry_bad|zll_cleaning_scan_lowfrac", Args) || regexp("skims_zllscan_lowfrac|retry_bad|zll_cleaning_scan_lowfrac", JobBatchName))'
    echo "[INFO] Active/idle/held target jobs matching lowfrac scan paths:"
    condor_q -constraint "$target_constraint" -af ClusterId ProcId JobStatus HoldReason JobBatchName Args | head -80
    echo
    echo "[INFO] Account totals for context:"
    condor_q "$USER" -totals
    echo
    echo "[INFO] Most recent non-empty lowfrac retry log directory:"
    latest_retry_dir=""
    for retry_dir in $(find skims_zllscan_lowfrac/condor_retry_logs -mindepth 1 -maxdepth 1 -type d 2>/dev/null | sort -r); do
      if find "$retry_dir" -type f -name "*.out" -print -quit | grep -q .; then
        latest_retry_dir="$retry_dir"
        break
      fi
    done
    if [[ -n "$latest_retry_dir" ]]; then
      echo "  $latest_retry_dir"
      echo -n "  stdout files: "
      find "$latest_retry_dir" -type f -name "*.out" | wc -l
      echo -n "  stderr files: "
      find "$latest_retry_dir" -type f -name "*.err" | wc -l
      clusters=$(find "$latest_retry_dir" -type f -name "condor.*.*.out" | sed -E 's/.*condor\.([0-9]+)\..*/\1/' | sort -u | tr '\n' ' ')
      if [[ -n "$clusters" ]]; then
        echo "  cluster(s): $clusters"
      fi
    else
      echo "  none found"
    fi
    ;;

  zll_badchunks_lowfrac_scan)
    python3 tools/submit_bad_skim_retries.py \
      --skimBase skims_zllscan_lowfrac \
      --tagGlob 'f*dr*' \
      --summaryOnly
    ;;

  zll_check_lowfrac_scan)
    python3 tools/run_zll_cleaning_scan.py \
      --step check \
      --nPoints 18 \
      --seed 26101 \
      --fracMin 0.50 \
      --fracMax 0.82 \
      --drMin 0.30 \
      --drMax 0.48 \
      --filesPerJob 30 \
      --configOutDir configs/zll_cleaning_scan_lowfrac \
      --commandScript guidescripts/zll_cleaning_scan_lowfrac_commands.sh \
      --skimBase skims_zllscan_lowfrac \
      --plotBase plots_zll_cleaning_scan_lowfrac/2024 \
      --webBase /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCleanScan_2024_lowfrac \
      --reuseFilelistsFromBase skims_zllscan/f075dr040
    ;;

  zll_retry_lowfrac_badchunks)
    ensure_cms_proxy
    python3 tools/submit_bad_skim_retries.py \
      --skimBase skims_zllscan_lowfrac \
      --tagGlob 'f*dr*' \
      --requestMemory 4096
    ;;

  zll_after_submit_lowfrac_scan)
    python3 tools/run_zll_cleaning_scan.py \
      --step after-submit \
      --nPoints 18 \
      --seed 26101 \
      --fracMin 0.50 \
      --fracMax 0.82 \
      --drMin 0.30 \
      --drMax 0.48 \
      --filesPerJob 30 \
      --configOutDir configs/zll_cleaning_scan_lowfrac \
      --commandScript guidescripts/zll_cleaning_scan_lowfrac_commands.sh \
      --skimBase skims_zllscan_lowfrac \
      --plotBase plots_zll_cleaning_scan_lowfrac/2024 \
      --webBase /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ZllCleanScan_2024_lowfrac \
      --reuseFilelistsFromBase skims_zllscan/f075dr040
    ;;

  met_filters_3_build|met_filters_50_build|met_filters_100_build|met_filters_3p125_build)
    met_filter_config="configs/met_filter_failures_2024.json"
    if [[ "${1:-}" == met_filters_3p125_* ]]; then
      met_filter_config="configs/met_filter_failures_2024_3p125pct.json"
    fi
    python3 tools/plot_met_filter_failures.py \
      --config "$met_filter_config" \
      --step build-filelist \
      --forceFilelist
    ;;

  met_filters_3_order|met_filters_50_order|met_filters_100_order|met_filters_3p125_order)
    met_filter_config="configs/met_filter_failures_2024.json"
    if [[ "${1:-}" == met_filters_3p125_* ]]; then
      met_filter_config="configs/met_filter_failures_2024_3p125pct.json"
    fi
    python3 tools/plot_met_filter_failures.py \
      --config "$met_filter_config" \
      --step order
    ;;

  met_filters_3_plot|met_filters_50_plot|met_filters_100_plot|met_filters_3p125_plot)
    met_filter_config="configs/met_filter_failures_2024.json"
    if [[ "${1:-}" == met_filters_3p125_* ]]; then
      met_filter_config="configs/met_filter_failures_2024_3p125pct.json"
    fi
    python3 tools/plot_met_filter_failures.py \
      --config "$met_filter_config" \
      --step plot
    ;;

  met_filters_3_redraw|met_filters_50_redraw|met_filters_100_redraw|met_filters_3p125_redraw)
    met_filter_config="configs/met_filter_failures_2024.json"
    if [[ "${1:-}" == met_filters_3p125_* ]]; then
      met_filter_config="configs/met_filter_failures_2024_3p125pct.json"
    fi
    python3 tools/plot_met_filter_failures.py \
      --config "$met_filter_config" \
      --step redraw
    ;;

  met_filters_3_all|met_filters_50_all|met_filters_100_all|met_filters_3p125_all)
    met_filter_config="configs/met_filter_failures_2024.json"
    if [[ "${1:-}" == met_filters_3p125_* ]]; then
      met_filter_config="configs/met_filter_failures_2024_3p125pct.json"
    fi
    python3 tools/plot_met_filter_failures.py \
      --config "$met_filter_config" \
      --step all \
      --forceFilelist
    ;;

  publish_met_filters_3|publish_met_filters_50|publish_met_filters_100|publish_met_filters_3p125)
    met_filter_config="configs/met_filter_failures_2024.json"
    if [[ "${1:-}" == publish_met_filters_3p125 ]]; then
      met_filter_config="configs/met_filter_failures_2024_3p125pct.json"
    fi
    python3 tools/publish_plots.py \
      --config "$met_filter_config" \
      --clean \
      --whiphtml /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py \
      --refreshIndexRoot /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly \
      --dirIndexer /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py \
      --indexTemplate /afs/desy.de/user/b/beinsam/www/templates/default.html
    ;;

  met_filters_3p125_screen)
    bash guidescripts/run_met_filters_3p125_screen.sh
    ;;

  met_filters_cleanup_stage)
    python3 tools/plot_met_filter_failures.py \
      --config configs/met_filter_failures_2024.json \
      --cleanupStage
    if [[ -f configs/met_filter_failures_2024_3p125pct.json ]]; then
      python3 tools/plot_met_filter_failures.py \
        --config configs/met_filter_failures_2024_3p125pct.json \
        --cleanupStage
    fi
    ;;

  copy_3p125_to_eos)
    bash guidescripts/copy_3p125pct2024_to_eos.sh
    ;;

  refresh_all_web_tiles)
    python3 tools/publish_plots.py \
      --webDirTree /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly \
      --galleryWidth 250 \
      --whiphtml /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py \
      --refreshIndexRoot /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly \
      --dirIndexer /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py \
      --indexTemplate /afs/desy.de/user/b/beinsam/www/templates/default.html
    ;;

  *)
    echo "Usage: bash commands.sh {zll_score_nominal|zll_diagnose_bins|zll_cutstage_submit|zll_cutstage_status|zll_cutstage_plot|zll_closure_full_loosemu|zll_export_closure_trees|zll_score_scan1|zll_plan_lowfrac_scan|zll_submit_lowfrac_scan|zll_proxy_status|zll_test_lowfrac_xrootd|zll_status_lowfrac_scan|zll_condor_lowfrac_scan|zll_badchunks_lowfrac_scan|zll_check_lowfrac_scan|zll_retry_lowfrac_badchunks|zll_after_submit_lowfrac_scan|met_filters_3p125_build|met_filters_3p125_order|met_filters_3p125_plot|met_filters_3p125_redraw|met_filters_3p125_all|met_filters_3p125_screen|publish_met_filters_3p125|copy_3p125_to_eos|met_filters_50_build|met_filters_50_order|met_filters_50_plot|met_filters_50_redraw|met_filters_50_all|publish_met_filters_50|met_filters_cleanup_stage|refresh_all_web_tiles}" >&2
    exit 2
    ;;
esac

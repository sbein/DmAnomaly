# coming back after 6 weeks and trying to remember the pipeline

# 0. Set up the analysis environment
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh
# official CMS golden JSON used below:
# certification/Cert_Collisions2024_378981_386951_Golden.json
# If XRootD/DAS starts complaining about auth, run the usual DESY/CMS proxy helper:
# genprox
# The pipeline now prefers the normal proxy at /afs/desy.de/user/b/beinsam/k5-ca-proxy.pem.

# 1. Quick local skimmer checks
python3 tools/skim_dataset.py --region sr0l --dasDataset "/Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM" --outFile tmp_sr0l_test.root --redirector "root://cmsxrootd.fnal.gov//" --maxFiles 1
python3 tools/skim_dataset.py --region cr2l_mumu --dasDataset "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM" --outFile tmp_cr2l_test.root --redirector "root://cmsxrootd.fnal.gov//" --maxFiles 1

# 2. Submit Condor skims from the manifest
# Current skim schema is version 12: if object definitions change, resubmit all
# skim jobs before merging or plotting so every region shares the same branch contract.
# Flavor flav1loosemu uses 30 GeV central fiducial jets with abs(eta)<2.5, cuts only on
# hardMET/MHT for the missing-energy baseline, writes hard recoil and lepton mT
# diagnostics, uses cleaned jets for MinMT in DY-cleaned regions, keeps raw-jet
# MinMT aliases, adds explicit TradMET/TradRecoil aliases, uses loose+isolated
# muons for the 1L lost-lepton CR and loose/no-isolation muons for the cleaned
# DY proxy. The explicit DY reco-Z-pT pre-cut is disabled; the post-cleaning
# hardMET baseline now defines the Zll proxy phase space.
# Defaults now request 4096 MB/job and wait before submitting if owner queue + new jobs would exceed 5000.
# Resubmission now cleans exact-tag skim outputs/filelists by default by moving them
# to skims/trash and deleting that trash directory in the background.
# Add --no-cleanExistingOutputs only for a deliberate append/debug workflow.
source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh

mv skims skimsold
mkdir skims
rm -rf skimsold &
python3 tools/submit_from_manifest.py --kind mc --group znunu --region sr0l --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group wlnu --region sr0l --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group ttjets --region sr0l --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr1l_mu --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group ttjets --region cr2l_mumu --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group wlnu --region cr1l_mu --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group ttjets --region cr1l_mu --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group qcd --region cr1l_mu --filesPerJob 10
python3 tools/submit_from_manifest.py --kind data --group jetmet --region sr0l --filesPerJob 10 --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json
python3 tools/submit_from_manifest.py --kind data --group jetmet --region cr2l_mumu --filesPerJob 10 --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json
python3 tools/submit_from_manifest.py --kind data --group jetmet --region cr1l_mu --filesPerJob 10 --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json

# 2b. Fast Z(ll)->Z(nunu) closure retest after a DY-cleaning change
# This is enough to test the MC proxy closure before rerunning every control region.
python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 10
python3 tools/submit_from_manifest.py --kind mc --group znunu --region sr0l --filesPerJob 10
# wait for those jobs, then:
python3 tools/mergechunks.py --year 2024 --skimBase skims --skipData --onlyTagRegex '^(DYto2L-.*__cr2l_mumu|Zto2Nu-.*__sr0l)$'
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_closure_2024.json
python3 tools/publish_plots.py --config configs/zll_cleaning_closure_2024.json --tag flav1loosemu --clean --whiphtml /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py --refreshIndexRoot /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly --dirIndexer /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py --indexTemplate /afs/desy.de/user/b/beinsam/www/templates/default.html
bash commands.sh zll_score_nominal

# 3. Merge chunks and write manifests
python3 tools/mergechunks.py --year 2024 --skimBase skims

# 4. Make control-region plots
python3 tools/plot_control_regions.py --config configs/control_region_2l_mumu_2024.json &
python3 tools/plot_control_regions.py --config configs/control_region_1l_mu_2024.json &
python3 tools/plot_lost_lepton_closure.py --config configs/lost_lepton_closure_2024.json &
python3 tools/plot_zll_cleaning_closure.py --config configs/zll_cleaning_closure_2024.json
python3 tools/plot_stitching_validation.py --config configs/stitching_validation_2024.json
python3 tools/score_zll_closure_pyroot.py --config configs/zll_cleaning_closure_2024.json --output scan_summaries/zll_closure_nominal_pyroot_scores.csv --only genBosonPt --only genBinVar --only hardMET_pt --only recoil_pt --only HT --only nJetSelected --only Jet1_pt --only Jet3_eta

# 4b. Optional aside: dimuon-cleaning optimization scan for Z(ll cleaned) -> Z(nunu) closure
# This is not part of the nominal production sequence. It scans DY lepton-jet
# cleaning parameters and publishes one closure page per flavor. Because this is
# a shape optimization, the status/check step requires identical DY input
# processing across all flavors; if nRaw differs, do not compare the points.
# Use the normal proxy made by genprox; no private proxy directory is needed.
bash commands.sh zll_proxy_status
# Optional login-node smoke test. The real gate is the status/check loop below,
# because some XRootD failures are transient or worker-node dependent.
bash commands.sh zll_test_lowfrac_xrootd
bash commands.sh zll_plan_lowfrac_scan
bash commands.sh zll_submit_lowfrac_scan
# while waiting, this shows only the lowfrac scan/retry jobs, not unrelated jobs under the account:
bash commands.sh zll_condor_lowfrac_scan
# wait for the scan Condor jobs to finish
bash commands.sh zll_status_lowfrac_scan
bash commands.sh zll_badchunks_lowfrac_scan
bash commands.sh zll_check_lowfrac_scan
# if the check reports input_failures, incomplete_inputs, missing_roots, or nRaw_mismatch:
bash commands.sh zll_retry_lowfrac_badchunks
# wait for retry Condor jobs to finish, then repeat the status/check pair until clean:
bash commands.sh zll_condor_lowfrac_scan
bash commands.sh zll_status_lowfrac_scan
bash commands.sh zll_badchunks_lowfrac_scan
bash commands.sh zll_check_lowfrac_scan
# only after the check is clean, merge, draw, and publish all scan flavors:
bash commands.sh zll_after_submit_lowfrac_scan

# 4c. Z(ll cleaned) -> Z(nunu) cut-stage pT(V) diagnostic
# This special skim keeps all raw NanoAOD events in a compact tEvent tree and
# writes cumulative passStage_* flags for lumi, MET filters, very-loose muon
# acceptance, region leptons, DY cleaning, cleaned JetID, hard-MET preselection,
# trigger, and then leading cleaned-jet pT > 100 and 250 GeV. It is intentionally
# small: 3 Nano files each for Z and DY in pT(V)=200-400, 400-600, and 600+.
# The plotting step stitches those slices by cross section into one unified
# pT(V) diagnostic page. Use it when the raw generator pT(V) closure is good
# but the reco-level cleaned-DY closure drifts.
bash commands.sh zll_cutstage_submit
bash commands.sh zll_cutstage_status
# wait for the 18 diagnostic Condor jobs to finish, then:
bash commands.sh zll_cutstage_plot

# 5. Publish plots to the DESY web area
# --tag publishes to sibling folders such as LLClosure_2024_flav1loosemu.
# Reusing the same tag with --clean replaces that tagged folder in place.
# Current tag flav1loosemu means loose+isolated 1L muons, loose/no-isolation DY
# proxy muons, and no explicit reco-Z-pT pre-cut before cleaned hardMET selection.
python3 tools/publish_plots.py --config configs/control_region_2l_mumu_2024.json --config configs/control_region_1l_mu_2024.json --config configs/lost_lepton_closure_2024.json --config configs/zll_cleaning_closure_2024.json --config configs/stitching_validation_2024.json --tag flav1loosemu --clean --whiphtml /data/dust/user/beinsam/FastSim/ScaleFactors/CMSSW_15_0_16/src/tools/whiphtml.py --refreshIndexRoot /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly --dirIndexer /afs/desy.de/user/b/beinsam/www/dir_indexer_pre2024.py --indexTemplate /afs/desy.de/user/b/beinsam/www/templates/default.html

# 5b. Detector/MET-filter diagnostic plots from a 50-file JetMET development sample
# These plots compare pass-all-filter selected data points against a stack of
# selected events in which at least one configured MET filter is false.
# Multi-fail events are assigned to the rarest failing filter first, while the
# drawn stack order puts the largest exclusive components on top.
# One-shot local development command:
bash commands.sh met_filters_50_all
bash commands.sh publish_met_filters_50
# If an xrdcp/worker is interrupted, remove inactive staged ROOT files from /tmp/$USER:
bash commands.sh met_filters_cleanup_stage
# Equivalent stepped workflow:
bash commands.sh met_filters_50_build
bash commands.sh met_filters_50_order
bash commands.sh met_filters_50_plot
bash commands.sh publish_met_filters_50
bash commands.sh met_filters_cleanup_stage
# For style-only redraws after a plot step has produced/cached histograms:
bash commands.sh met_filters_50_redraw
bash commands.sh publish_met_filters_50

# 5c. First approved partial unblinding: random 3.125% = 1/32 JetMET file slice
# This uses the same MET-filter diagnostic machinery, but chooses a deterministic
# file-level 1/32 subset from the existing JetMET sr0l filelists. This is the
# working "small data" universe for early unblinding and for Junwen's starter exercise.
bash commands.sh met_filters_3p125_build
bash commands.sh met_filters_3p125_order
bash commands.sh met_filters_3p125_plot
bash commands.sh publish_met_filters_3p125
bash commands.sh met_filters_cleanup_stage
# Detached version of the order+plot+publish+cleanup sequence:
bash commands.sh met_filters_3p125_screen

# 5d. Prepare the same 3.125% file slice for lxplus/EOS
# This makes an lxplus-ready bundle with the selected file list, golden JSON,
# PyROOT starter scripts, and a script that runs xrdcp directly from lxplus.
bash commands.sh copy_3p125_to_eos
# From the laptop bridge, copy the printed bundle to lxplus/EOS, then on lxplus:
#   voms-proxy-init -voms cms
#   cd /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/transfer_3p125pct2024
#   nohup bash run_xrdcp_to_eos.sh > xrdcp_3p125pct2024_$(date +%Y%m%d_%H%M%S).log 2>&1 &

# 6. Build the stable training inputs used by the ML scripts
mkdir -p training_samples
hadd -f training_samples/data.root skims/bigchunks/Data_JetMET_Run2024*__sr0l.root
cp skims/bigchunks/Zto2Nu__sr0l.root training_samples/bkgmodel_znunu.root
hadd -f training_samples/bkgproxy_mumu.root skims/bigchunks/Data_JetMET_Run2024*__cr2l_mumu.root
cp skims/bigchunks/DY__cr2l_mumu.root training_samples/bkgproxy_mumu_mc.root
# Compact two-tree MC closure feature file for DCTR/anomaly follow-up:
#   DY tree event_weight = lumi_weight * global closure proxy scale
#   ZToNuNu tree event_weight = lumi_weight
bash commands.sh zll_export_closure_trees

# 7. Train/apply the ML stages
python3 tools/train_anomaly_classifier.py --config configs/ml_anomaly_sr_partial_2024.json
python3 tools/refineSimulationToData.py --config configs/ml_dctr_2l_mumu_2024.json
python3 tools/apply_dcrt_weights.py --config configs/ml_apply_dctr_2024.json

# 8. Useful spot checks
find skims/manifests -type f | sort
ls -latr plots_cr/2024/2l_mumu plots_cr/2024/1l_mu plots_lost_lepton_closure/2024 plots_stitching/2024 plots_dctr plots_anomaly

# 9. MC completeness notes for the next pass
# Already covered in the current manifest:
#   Z->nunu PTNuNu 40to100, 100to200, 200to400, 400to600, 600
#   DY PTLL 100to200, 200to400, 400to600, 600
#   W->lnu PTLNu 40to100, 100to200, 200to400, 400to600, 600
#   QCD HT 70to100 through 2000
# Confirmed in DAS but not yet added because XSDB has no value in hand:
#   DYto2L-2Jets_Bin-2J-MLL-50-PTLL-40to100_... realistic_v2-v3
# Worth adding once dataset names and XSDB values are confirmed:
#   diboson WW/WZ/ZZ, single-top tW, ttW/ttZ
# Nice later completeness rather than first-order CR drivers:
#   triboson WWW/WWZ/WZZ/ZZZ and other rare EW/top processes

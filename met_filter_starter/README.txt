Run this persistent transfer bundle on lxplus:

  cd /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/transfer_3p125pct2024
  voms-proxy-init -voms cms
  nohup bash run_xrdcp_to_eos.sh > xrdcp_3p125pct2024_$(date +%Y%m%d_%H%M%S).log 2>&1 &
  tail -f xrdcp_3p125pct2024_*.log
  cd /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/code
  python3 make_met_filter_hists.py 1
  python3 make_met_filter_hists.py
  python3 plot_met_filters.py met_filter_hists.root

Or submit one histogram job per ROOT file:

  cd /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/code
  bash submit_met_filter_hists_condor.sh
  condor_q
  python3 plot_met_filters.py "../hists_3p125pct2024/*.root"

The event-loop script is intentionally PyROOT-based and self-contained for teaching.

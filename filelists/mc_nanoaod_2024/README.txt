MC NanoAOD file lists for the 2024 DmAnomaly DY and Z->invisible closure workflow.

These lists were aggregated from the materialized NAF skim submission file lists:
  /data/dust/user/beinsam/DarkMatterAnomaly/CMSSW_15_0_16/src/skims/filelists

Contents:
  datasets_used.tsv          group, primary, DAS dataset name, file count, and list paths
  dy/*.txt                   full root:// file URLs for DY cr2l_mumu samples
  znunu/*.txt                full root:// file URLs for Z->nunu sr0l samples
  first20/{dy,znunu}/*.txt   first 20 URLs per dataset for lightweight lxplus/EOS copies
  storepaths/{dy,znunu}/*.txt same files as /store/... paths without redirector
  all_dy_cr2l_mumu.txt
  all_znunu_sr0l.txt
  all_dy_and_znunu.txt
  copy_first20_to_eos.sh     xrdcp helper for the first20 lists

Default first20 copy destination:
  /eos/cms/store/group/phys_susy/pMSSMScan/DmAnomaly/Samples/MC2024_DY_ZNuNu_first20

Dry run:
  DRY_RUN=1 bash filelists/mc_nanoaod_2024/copy_first20_to_eos.sh

Real copy:
  bash filelists/mc_nanoaod_2024/copy_first20_to_eos.sh

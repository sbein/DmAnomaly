# DmAnomaly

CMS Run 3 high-MET hadronic anomaly-search framework, developed initially on the DESY NAF in:

`/data/dust/user/beinsam/DarkMatterAnomaly/CMSSW_15_0_16/src`

The current workflow covers NanoAOD skimming, Condor submission, merging, data/MC control-region plotting, MET-filter diagnostics, Z(ll)-cleaning closure checks, lost-lepton closure checks, stitching validation, DCTR/anomaly-training utilities, and DESY-style HTML plot publishing.

## Repository Contents

- `tools/`: skimmers, Condor submitters, merge tools, plotting scripts, DCTR/anomaly scripts, diagnostics, and export utilities.
- `configs/`: JSON configuration for eras, datasets, regions, triggers, CR plots, closure tests, stitching, MET-filter studies, and ML steps.
- `certification/`: golden JSON and related certification inputs.
- `guidescript.sh`, `commands.sh`, `guidescripts/`: step-by-step run commands and focused study runbooks.
- `met_filter_starter/`: small PyROOT/Condor starter exercise for the 3.125% unblinded MET-filter study on lxplus.
- `docs/`: framework and migration notes.
- `dataset_xsec_lumi.csv`: process metadata used by the current Run 3 workflow.

Large ROOT outputs, skims, plots, models, and training ntuples are intentionally not tracked by git. They should be copied between sites explicitly when needed.

## First NAF Freeze

This initial repository state is intended to freeze the working DESY NAF analysis code before the lxplus migration. A future branch can preserve the NAF-specific publishing paths while `master`/`main` evolves toward CERN lxplus/EOS defaults.


"""
Draft Run-3 2024 sample manifest extension.

This file is intentionally not wired into submit_from_manifest.py yet.  It is a
staging area for the next background-completeness pass: current production
samples from samples.py plus monojet-note-inspired candidate minor backgrounds.

Fill the TODO cross sections from GRASP/XSDB before switching the pipeline to
use this file as the default bookkeeping source.
"""

from copy import deepcopy

from samples import (
    data_lumi_invfb,
    das_nanoaod as _das_nanoaod_base,
    datasetsByYear as _datasetsByYear_base,
    leff_fb as _leff_fb_base,
    luminosity_invfb,
    nevents_das as _nevents_das_base,
    xsec_pb as _xsec_pb_base,
)


datasetsByYear = deepcopy(_datasetsByYear_base)
das_nanoaod = deepcopy(_das_nanoaod_base)
xsec_pb = deepcopy(_xsec_pb_base)
nevents_das = deepcopy(_nevents_das_base)
leff_fb = deepcopy(_leff_fb_base)


# Candidate groups from AN-23-206 monojet bookkeeping.  Keep separate from the
# active groups until DAS path + xsec + generated-event counts are validated.
candidate_groups_2024 = {
    "singletop": [
        "TQbarto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8",
        "TbarQto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8",
        "TQbartoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8",
        "TbarQtoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8",
        "TWminustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8",
        "TbarWplustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8",
    ],
    "diboson": [
        "WW_TuneCP5_13p6TeV_pythia8",
        "WZ_TuneCP5_13p6TeV_pythia8",
        "ZZ_TuneCP5_13p6TeV_pythia8",
    ],
    "ewk_vjets": [
        "VBFto2Nu_TuneCP5_13p6TeV_madgraph-pythia8",
        "VBFto2L_MLL-50_TuneCP5_13p6TeV_madgraph-pythia8",
        "VBFtoLNu_TuneCP5_13p6TeV_madgraph-pythia8",
    ],
    "qcd_extra_low_ht": [
        "QCD-4Jets_Bin-HT-40to70_TuneCP5_13p6TeV_madgraphMLM-pythia8",
    ],
}


candidate_das_nanoaod_2024 = {
    # These path stems follow the Summer24 NanoAODv15 convention used by the
    # current samples.  They still need explicit DAS/GRASP confirmation.
    name: f"/{name}/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM"
    for group in candidate_groups_2024.values()
    for name in group
}


candidate_xsec_pb_2024_todo = {
    name: None
    for group in candidate_groups_2024.values()
    for name in group
}


# Cross sections quoted in AN-23-206 for the 2022/2023 monojet analysis.  These
# are useful references, but do not blindly use them for 2024 production until
# the exact 2024 dataset/process entry is confirmed in GRASP.
monojet_note_xsec_pb_reference = {
    "TQbarto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8": 87.10,
    "TbarQto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8": 52.64,
    "TQbartoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8": 42.90,
    "TbarQtoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8": 25.92,
    "WW_TuneCP5_13p6TeV_pythia8": 80.50,
    "WZ_TuneCP5_13p6TeV_pythia8": 29.10,
    "ZZ_TuneCP5_13p6TeV_pythia8": 13.01,
    "QCD-4Jets_Bin-HT-40to70_TuneCP5_13p6TeV_madgraphMLM-pythia8": 3.131e8,
    "VBFto2Nu_TuneCP5_13p6TeV_madgraph-pythia8": 4.127,
    "VBFto2L_MLL-50_TuneCP5_13p6TeV_madgraph-pythia8": 7.630,
    "VBFtoLNu_TuneCP5_13p6TeV_madgraph-pythia8": 41.07,
}

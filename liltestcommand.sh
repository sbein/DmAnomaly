python3 tools/skim_dataset.py --dasDataset "/Zto2Nu-2Jets_Bin-2J-PTNuNu-200to400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM" --axis MHT --outFile tmp_unit_test.root --redirector "root://cmsxrootd.fnal.gov//" --maxFiles 1

python3 tools/skim_dataset.py --doDYClean --dyLepton el --dasDataset "/DYto2L-2Jets_Bin-2J-MLL-50-PTLL-100to200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2-v2/NANOAODSIM" --outFile tmp_unit_test.root --redirector "root://cmsxrootd.fnal.gov//" --maxFiles 1

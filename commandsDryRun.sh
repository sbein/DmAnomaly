source /cvmfs/sft.cern.ch/lcg/views/LCG_106_cuda/x86_64-el9-gcc11-opt/setup.sh

#dry-run
python tools/prepare_skims.py
python tools/train_anomaly_classifier.py 
#can do:
python tools/plot_anomaly_scores.py
python tools/refineSimulationToData.py
python tools/apply_dcrt_weights.py
#set flag with weighted thingy
python tools/plot_anomaly_scores.py
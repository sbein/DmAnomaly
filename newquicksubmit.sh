python3 tools/submit_from_manifest.py --kind mc --group qcd --region cr1l_mu --filesPerJob 3
python3 tools/submit_from_manifest.py --kind data --group jetmet --region sr0l --filesPerJob 10 --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json
python3 tools/submit_from_manifest.py --kind data --group jetmet --region cr2l_mumu --filesPerJob 10 --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json
python3 tools/submit_from_manifest.py --kind data --group jetmet --region cr1l_mu --filesPerJob 10 --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json


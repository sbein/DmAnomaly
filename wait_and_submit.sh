#!/usr/bin/env bash
set -euo pipefail

USER_NAME="beinsam"
THRESHOLD=100
SLEEP_SECONDS=600   # 10 minutes

LOG_PREFIX="[wait_and_submit]"

get_condor_total_jobs() {
    condor_q 2>/dev/null | awk -v user="$USER_NAME" '
        $0 ~ "^Total for " user ":" {
            # Example line:
            # Total for beinsam: 5000 jobs; 0 completed, ...
            print $4
            found = 1
            exit
        }
        END {
            if (!found) exit 1
        }
    '
}

submit_jobs() {
    echo "$(date) $LOG_PREFIX threshold reached; submitting jobs..."

    python3 tools/submit_from_manifest.py --kind mc --group znunu --region sr0l --filesPerJob 3
    python3 tools/submit_from_manifest.py --kind mc --group dy --region cr2l_mumu --filesPerJob 3
    python3 tools/submit_from_manifest.py --kind mc --group ttjets --region cr2l_mumu --filesPerJob 3
    python3 tools/submit_from_manifest.py --kind mc --group wlnu --region cr1l_mu --filesPerJob 3
    python3 tools/submit_from_manifest.py --kind mc --group ttjets --region cr1l_mu --filesPerJob 3
    python3 tools/submit_from_manifest.py --kind mc --group qcd --region cr1l_mu --filesPerJob 3

    python3 tools/submit_from_manifest.py --kind data --group jetmet --region sr0l --filesPerJob 3 \
        --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json

    python3 tools/submit_from_manifest.py --kind data --group jetmet --region cr2l_mumu --filesPerJob 3 \
        --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json

    python3 tools/submit_from_manifest.py --kind data --group jetmet --region cr1l_mu --filesPerJob 3 \
        --lumiMask certification/Cert_Collisions2024_378981_386951_Golden.json

    echo "$(date) $LOG_PREFIX done submitting."
}

echo "$(date) $LOG_PREFIX starting. Will submit when $USER_NAME has <= $THRESHOLD total Condor jobs."

while true; do
    if ! total_jobs="$(get_condor_total_jobs)"; then
        echo "$(date) $LOG_PREFIX could not parse total jobs from plain condor_q; retrying in ${SLEEP_SECONDS}s."
        sleep "$SLEEP_SECONDS"
        continue
    fi

    total_jobs="$(echo "$total_jobs" | tr -d '[:space:]')"

    if ! [[ "$total_jobs" =~ ^[0-9]+$ ]]; then
        echo "$(date) $LOG_PREFIX parsed non-numeric job count '$total_jobs'; retrying in ${SLEEP_SECONDS}s."
        sleep "$SLEEP_SECONDS"
        continue
    fi

    echo "$(date) $LOG_PREFIX $USER_NAME has $total_jobs total Condor jobs."

    if (( total_jobs <= THRESHOLD )); then
        submit_jobs
        exit 0
    fi

    sleep "$SLEEP_SECONDS"
done

#!/usr/bin/env bash
set -euo pipefail

session="metfilt3p125_$(date +%Y%m%d_%H%M%S)"
workdir="$(pwd)"
mkdir -p logs
log="logs/${session}.log"

payload="cd '$workdir' && { bash commands.sh met_filters_3p125_order; bash commands.sh met_filters_3p125_plot; bash commands.sh publish_met_filters_3p125; bash commands.sh met_filters_cleanup_stage; } > '$workdir/$log' 2>&1"

if command -v screen >/dev/null 2>&1; then
  screen -dmS "$session" bash -lc "$payload"
  echo "[DONE] Started screen session: $session"
  echo "[INFO] Attach with: screen -r $session"
else
  nohup bash -lc "$payload" >/dev/null 2>&1 &
  echo "[DONE] screen not found; started nohup job instead"
fi
echo "[INFO] Log: $log"

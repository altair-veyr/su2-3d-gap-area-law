#!/bin/bash
# Workstation chain (no agent), 14 Dec: priority order  n = 8 plan  ->  beta = 2 node of the 3x3 code (R = 16, 48 jobs + merge)
# ->  resume the n = 12 queue. Replaces the waiting loops of seed-n8/fast_n8.sh and seed-n8/hold_n12.sh (killed with SIGKILL so
# that their resume traps do not fire). The n12l9 dispatcher (pid $1) and the suspended n = 12 simulations (seed-n8/held_pids.txt)
# stay stopped until the beta = 2 merge has finished, then get SIGCONT.
# Launch: setsid nohup ./chain_prio.sh DISPATCHER_PID > chain_prio.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; HERE=$ROOT/seed-3x3; N8=$ROOT/seed-n8; DP=$1
PIDS=$(cat $N8/held_pids.txt)
log() { echo "$(date '+%F %T') $*"; }
resume() { kill -CONT "$DP" 2>/dev/null; for p in $PIDS; do kill -CONT "$p" 2>/dev/null; done; log "n = 12 dispatcher $DP and simulations resumed"; }
trap 'resume; exit 1' TERM INT
log "waiting for $N8/out/DONE (n = 8 plan)"
while [ ! -e "$N8/out/DONE" ]; do sleep 120; done
log "n = 8 done; starting beta = 2 jobs ($(wc -l < $HERE/jobs.txt))"; mkdir -p "$HERE/out"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $HERE/jobs.txt $HERE/out > $HERE/out/dispatcher.log 2>&1 < /dev/null & )
sleep 120; while [ ! -e "$HERE/out/DONE" ]; do sleep 120; done
log "beta = 2 jobs done; merging"
( cd $HERE && nice $ROOT/.venv/bin/python -B queue3.py $HERE/out 8 16 24 merge > $HERE/out/merge.log 2>&1 ) && log "merge ok" || log "merge FAILED (see out/merge.log)"
resume

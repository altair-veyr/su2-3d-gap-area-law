#!/bin/bash
# Workstation chain (no agent), 14 Dec 16:50 — priority order decided with the author:
#   (1) beta = 2 node of the 3x3 code (48 jobs + merge, ~45 core-h; rigorous)  ->  (2) n = 8 plan (resume; numerical test of the
#   pre-registered prediction)  ->  (3) n = 12, l_m = 9 queue (resume).
# Replaces chain_prio.sh (killed with SIGKILL). Pauses with SIGSTOP only our own processes: the n = 8 dispatcher and its running
# simulations (hb3d_aniso writing into seed-n8/out); the n = 12 dispatcher and simulations are already stopped (seed-n8/held_pids.txt).
# Launch: setsid nohup ./chain_prio2.sh N8_DISPATCHER_PID N12_DISPATCHER_PID > chain_prio2.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; HERE=$ROOT/seed-3x3; N8=$ROOT/seed-n8; D8=$1; D12=$2
P12=$(cat $N8/held_pids.txt)
log() { echo "$(date '+%F %T') $*"; }
P8=$(pgrep -f "hb3d_aniso.*seed-n8/out" | tr '\n' ' ')
echo "$P8" > $HERE/held_n8_pids.txt
resume_all() { kill -CONT "$D8" 2>/dev/null; for p in $P8; do kill -CONT "$p" 2>/dev/null; done; kill -CONT "$D12" 2>/dev/null; for p in $P12; do kill -CONT "$p" 2>/dev/null; done; log "everything resumed (signal)"; }
trap 'resume_all; exit 1' TERM INT
kill -STOP "$D8"; for p in $P8; do kill -STOP "$p"; done
log "n = 8 paused: dispatcher $D8 and $(echo $P8 | wc -w) simulations"
mkdir -p "$HERE/out"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $HERE/jobs.txt $HERE/out > $HERE/out/dispatcher.log 2>&1 < /dev/null & )
log "beta = 2 jobs started ($(wc -l < $HERE/jobs.txt))"
sleep 120; while [ ! -e "$HERE/out/DONE" ]; do sleep 120; done
log "beta = 2 jobs done; merging"
( cd $HERE && nice $ROOT/.venv/bin/python -B queue3.py $HERE/out 8 16 24 merge > $HERE/out/merge.log 2>&1 ) && log "merge ok" || log "merge FAILED (see out/merge.log)"
kill -CONT "$D8"; for p in $P8; do kill -CONT "$p" 2>/dev/null; done; log "n = 8 resumed"
while [ ! -e "$N8/out/DONE" ]; do sleep 120; done
log "n = 8 done"
kill -CONT "$D12"; for p in $P12; do kill -CONT "$p" 2>/dev/null; done; log "n = 12 dispatcher $D12 and simulations resumed"

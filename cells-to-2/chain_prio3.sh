#!/bin/bash
# Workstation chain (no agent), 15 Dec: after the n = 8 plan, run the cells on [1.81, 2.00] (cells-to-2/jobs_par.txt, 409 jobs,
# ~715 core-h) and finish_cells.sh; only then resume the n = 12 queue. Replaces the tail of seed-3x3/chain_prio2.sh (killed with
# SIGKILL so that its resume trap does not fire). Launch: setsid nohup ./chain_prio3.sh N12_DISPATCHER_PID > chain_prio3.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
ROOT=<project root>/; HERE=$ROOT/cells-to-2; N8=$ROOT/seed-n8; D12=$1
P12=$(cat $N8/held_pids.txt)
log() { echo "$(date '+%F %T') $*"; }
resume12() { kill -CONT "$D12" 2>/dev/null; for p in $P12; do kill -CONT "$p" 2>/dev/null; done; log "n = 12 dispatcher $D12 and simulations resumed"; }
trap 'resume12; exit 1' TERM INT
log "waiting for $N8/out/DONE"
while [ ! -e "$N8/out/DONE" ]; do sleep 120; done
log "n = 8 done; starting cells ($(wc -l < $HERE/jobs_par.txt) jobs)"; mkdir -p "$HERE/out"
( cd $ROOT/backgrounds && MAXJOBS=30 MAXLOAD=30 nohup ./bkg_queue.sh $HERE/jobs_par.txt $HERE/out > $HERE/out/dispatcher.log 2>&1 < /dev/null & )
sleep 120; while [ ! -e "$HERE/out/DONE" ]; do sleep 300; done
log "cell jobs done; finish_cells.sh"
( cd $ROOT && bash cells-to-2/finish_cells.sh > $HERE/out/finish.log 2>&1 ); log "finish_cells exit $? ($(tail -1 $HERE/out/finish.log))"
resume12

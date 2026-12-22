#!/bin/zsh
# run_job.sh n W seconds workers  -- runs the exact search for one (n, W) with prefix-split workers,
# stops the others once one worker finds a schedule, writes n<n>_W<W>.summary
n=$1; W=$2; secs=$3; nw=$4; D=4
dir=$(cd "$(dirname "$0")" && pwd); cd "$dir"
pids=()
for ((i=0; i<nw; i++)); do
  ./nowaste $n $W $secs $D $i $nw 25 > n${n}_W${W}_w${i}.log 2>&1 &
  pids+=($!)
done
echo "started $(date) n=$n W=$W workers=$nw pids=${pids[*]}" > n${n}_W${W}.summary
while true; do
  sleep 30
  if grep -q FOUND n${n}_W${W}_w*.log 2>/dev/null; then
    kill ${pids[*]} 2>/dev/null
    echo "RESULT n=$n W=$W: FOUND ($(date))" >> n${n}_W${W}.summary
    grep -h -A$((n*(n-1)/2+W)) FOUND n${n}_W${W}_w*.log | head -$((n*(n-1)/2+W+1)) >> n${n}_W${W}.summary
    exit 0
  fi
  alive=0; for p in ${pids[*]}; do kill -0 $p 2>/dev/null && alive=1; done
  if [[ $alive -eq 0 ]]; then
    if grep -q TIMEOUT n${n}_W${W}_w*.log; then echo "RESULT n=$n W=$W: INCONCLUSIVE (timeout) ($(date))" >> n${n}_W${W}.summary
    else echo "RESULT n=$n W=$W: NONE, schedule with <= $W waste does not exist ($(date))" >> n${n}_W${W}.summary; fi
    cat n${n}_W${W}_w*.log | grep -v "^  " >> n${n}_W${W}.summary
    exit 0
  fi
done

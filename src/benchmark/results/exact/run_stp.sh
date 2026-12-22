#!/bin/zsh
# run_stp.sh n g workers [D] -- two-stage search for n wires and g gates, prefix-split over workers,
# no time limit; stops the siblings once one worker finds a schedule; writes stp_n<n>_g<g>.summary
n=$1; g=$2; nw=$3; D=${4:-6}
dir=$(cd "$(dirname "$0")" && pwd); cd "$dir"
pids=()
for ((i=0; i<nw; i++)); do
  ./stp_synth $n $g $D $i $nw > stp_n${n}_g${g}_w${i}.log 2>&1 &
  pids+=($!)
done
echo "started $(date) n=$n g=$g workers=$nw D=$D pids=${pids[*]}" > stp_n${n}_g${g}.summary
while true; do
  sleep 20
  if grep -q FOUND stp_n${n}_g${g}_w*.log 2>/dev/null; then
    kill ${pids[*]} 2>/dev/null
    echo "RESULT n=$n g=$g: FOUND ($(date))" >> stp_n${n}_g${g}.summary
    f=$(grep -l FOUND stp_n${n}_g${g}_w*.log | head -1)
    grep -A$g FOUND $f | head -$((g+1)) >> stp_n${n}_g${g}.summary
    grep -A$g FOUND $f | uv run python check_schedule.py $n >> stp_n${n}_g${g}.summary 2>&1
    exit 0
  fi
  alive=0; for p in ${pids[*]}; do kill -0 $p 2>/dev/null && alive=1; done
  if [[ $alive -eq 0 ]]; then
    echo "RESULT n=$n g=$g: NONE, no schedule with $g gates ($(date))" >> stp_n${n}_g${g}.summary
    grep -h NONE stp_n${n}_g${g}_w*.log >> stp_n${n}_g${g}.summary
    exit 0
  fi
done

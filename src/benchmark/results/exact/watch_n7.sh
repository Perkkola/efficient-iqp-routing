#!/bin/zsh
# verdict per depth D: FOUND if any worker found, NONE if all workers exhausted
nworkers() { ls lay_n7_D$1_w*.log 2>/dev/null | wc -l | tr -d ' '; }
verdict() { if grep -q FOUND lay_n7_D$1_w*.log 2>/dev/null; then echo FOUND;
  elif [ "$(grep -l NONE lay_n7_D$1_w*.log 2>/dev/null | wc -l | tr -d ' ')" = "$(nworkers $1)" ]; then echo NONE; else echo RUNNING; fi; }
while true; do
  for D in 11 12 13 14; do
    if [ "$(verdict $D)" = FOUND ]; then
      for E in $(seq $((D+1)) 14); do pkill -f "layers 7 $E find" 2>/dev/null; done
      prev=$(verdict $((D-1)))
      if [ $D = 11 ] || [ "$prev" = NONE ]; then
        echo "minimum depth n=7: $D (D=$((D-1)): ${prev:-not run})"; grep -h -A1 FOUND lay_n7_D${D}_w*.log | head -2; exit 0
      fi
      break
    fi
  done
  if [ "$(verdict 11)" = NONE ] && [ "$(verdict 12)" = NONE ] && [ "$(verdict 13)" = NONE ] && [ "$(verdict 14)" = NONE ]; then
    echo "no circuit with depth <= 14: minimum depth n=7 is 15 (pair network)"; exit 0; fi
  sleep 30
done

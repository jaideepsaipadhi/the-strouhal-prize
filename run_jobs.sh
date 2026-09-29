#!/bin/sh
# worker: $1 = worker id (0/1), processes every 2nd job
i=0
while read a b m; do
  if [ $((i % 2)) -eq $1 ]; then MODE=$m python3 certify_osc.py $a $b 2>/dev/null | grep total >> cert_results_$1.jsonl; fi
  i=$((i+1))
done < jobs.txt

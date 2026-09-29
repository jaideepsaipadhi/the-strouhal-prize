#!/bin/sh
s=0.10
while [ $(echo "$s < 2.15" | bc -l) -eq 1 ]; do
  e=$(echo "$s + 0.05" | bc -l)
  timeout 1200 python3 /root/cyl/certify_osc.py $s $e
  s=$e
done

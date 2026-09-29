#!/bin/sh
s=2.45
while [ $(echo "$s < 4.10" | bc -l) -eq 1 ]; do
  e=$(echo "$s + 0.05" | bc -l)
  timeout 1200 python3 /root/cyl/certify_osc.py $s $e
  s=$e
done
for p in 4.724941 5.786847 8.183838; do timeout 1200 python3 /root/cyl/certify_osc.py $p $p; done

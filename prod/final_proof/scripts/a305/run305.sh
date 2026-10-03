#!/bin/sh
# 305 prototype batch (2 cores, <= 7 GB): coarse mesh M2 = (H0 3, S1 600, GROW 1.04) for K_c >= 6
export OMP_NUM_THREADS=2
M2="H0=3.0 S1=600 GROW=1.04"
env $M2 KC=2 OUT=street305_K2_m2.json python3 street305.py > street305_K2_m2.log 2>&1
env $M2 KC=4 python3 street305.py > street305_K4.log 2>&1
env $M2 KC=6 python3 street305.py > street305_K6.log 2>&1
env $M2 KC=6 AMPS=dns python3 street305.py > street305_K6_dns.log 2>&1
env $M2 KC=8 python3 street305.py > street305_K8.log 2>&1
env $M2 KC=8 AMPS=dns python3 street305.py > street305_K8_dns.log 2>&1

#!/bin/sh
# 319 local batch (2 cores, 7 GB). Fold location vs n_eta, n, K_c, inner source. trace amps A1 = 0.4975, cN 0.146 unless noted.
export OMP_NUM_THREADS=2 NXI=80 NK=1
r() { tag=$1; shift; env "$@" OUT=f319_$tag.json python3 street319.py > f319_$tag.log 2>&1; }
# s = 0 diagnostic (312 §3 setting, Q off, K_c 1)
for n in 64 128; do for i in 0 1; do env DIAG=1 KC=1 NC=$n INNER=$i OUT=diag319_n${n}_in$i.json python3 street319.py > diag319_n${n}_in$i.log 2>&1; done; done
r K8_n64_e1     KC=8 NC=64 NETA=1
r K8_n96_e1     KC=8 NC=96 NETA=1
r K8_n64_e1_in  KC=8 NC=64 NETA=1 INNER=1
r K8_n96_e1_in  KC=8 NC=96 NETA=1 INNER=1
for e in 1 2 3 4 6; do r K4_n48_e$e KC=4 NC=48 NETA=$e; done
for e in 1 3 6; do r K4_n64_e$e KC=4 NC=64 NETA=$e; done
r K4_n64_e3_in  KC=4 NC=64 NETA=3 INNER=1
r K4_n64_e6_in  KC=4 NC=64 NETA=6 INNER=1
r K8_n64_e3_in  KC=8 NC=64 NETA=3 INNER=1
r K4_n64_e3_NO0 KC=4 NC=64 NETA=3 NO0=1
r K4_n64_e3_dns KC=4 NC=64 NETA=3 AMPS=dns INNER=1
r K4_n64_e3_cN747 KC=4 NC=64 NETA=3 CN=7.47 INNER=1

#!/bin/sh
# 312 local batch (2 cores, <= 7 GB): reduced resolution, model inputs
export OMP_NUM_THREADS=2 NXI=80
env KC=8 NC=64 AMPS=trace A1=0.4975            python3 street312.py > street312_K8_trace_A050.log 2>&1
env KC=8 NC=64 AMPS=dns   A1=0.4975            python3 street312.py > street312_K8_dns_A050.log 2>&1
env KC=8 NC=64 AMPS=trace A1=0.4975 NO0=1      OUT=street312_K8_trace_A050_NO0.json python3 street312.py > street312_K8_trace_A050_NO0.log 2>&1
env KC=8 NC=64 AMPS=trace A1=0.4975 CN=7.47    python3 street312.py > street312_K8_trace_A050_cN747.log 2>&1
env KC=8 NC=64 AMPS=trace A1=0.20              python3 street312.py > street312_K8_trace_A020.log 2>&1
env KC=8 NC=96 AMPS=trace A1=0.20              python3 street312.py > street312_K8_n96_trace_A020.log 2>&1
env KC=8 NC=64 AMPS=trace A1=0.20 CN=7.47      python3 street312.py > street312_K8_trace_A020_cN747.log 2>&1
env KC=2 NC=24 AMPS=trace A1=0.20 ARB=1        OUT=street312_K2_arbcheck.json python3 street312.py > street312_K2_arbcheck.log 2>&1

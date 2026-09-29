#!/bin/bash
# 130 queue (sequential; shared 2-core box)
cd /root/cyl/prod/final_proof/scripts
python3 k0b_run.py 100 400 2 0.5 3 div 1.466 auto real
python3 k0b_run.py 30 120 1 0.3 3 div 1.466 auto real
python3 k0b_run.py 100 200 2 0.5 3 div 1.466 auto osn
python3 k0b_run.py 100 200 2 0.5 3 div 1.466 auto gauss
python3 k0b_run.py 100 800 4 0.5 3 div 1.466 auto gauss
python3 k0b_run.py 50 200 1 0.4 3 div 1.466 auto real

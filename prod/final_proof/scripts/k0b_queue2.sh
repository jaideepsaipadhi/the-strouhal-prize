#!/bin/bash
cd /root/cyl/prod/final_proof/scripts
python3 k0b_run.py 100 400 4 1 3 div 1.466 auto gauss
python3 k0b_run.py 300 1200 6 1.2 3 div 1.466 auto gauss
python3 k0b_run.py 30 120 1 0.3 3 div 1.466 auto gauss
python3 k0b_run.py 1000 4000 20 3 3 div 1.466 auto gauss
python3 k0b_run.py 3000 12000 60 6 3 div 1.466 auto gauss
python3 k0b_run.py 50 200 1 0.4 3 div 1.466 auto real

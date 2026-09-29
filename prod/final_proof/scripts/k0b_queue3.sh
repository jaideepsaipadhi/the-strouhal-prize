#!/bin/bash
cd /root/cyl/prod/final_proof/scripts
python3 k0b_run.py 1000 4000 25 4 3 div 1.466 auto gauss
python3 k0b_run.py 100 200 4 1 3 div 1.466 auto gauss
python3 k0b_run.py 100 800 4 1 3 div 1.466 auto gauss
python3 k0b_run.py 3000 12000 75 9 3 div 1.466 auto gauss

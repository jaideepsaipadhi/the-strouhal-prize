#!/bin/bash
# 140: sequential runs of trr_core.py (log trr_core.log)
cd "$(dirname "$0")"
L=trr_core.log
python3 -u trr_core.py diag 8 16 0,1,2,4,8,16 0,0.5,1 >> $L 2>&1
python3 -u trr_core.py coupled 4 >> $L 2>&1
python3 -u trr_core.py diag 12 16 0,1,2,4,16 0,0.5,1 >> $L 2>&1
python3 -u trr_core.py diag 16 16 0,1,2,16 0,0.5,1 >> $L 2>&1
python3 -u trr_core.py coupled 5 >> $L 2>&1
echo DONE >> $L

#!/bin/bash
# 322 batch (local, 2 cores, 7 GB). k = 1 LINEAR (QOFF) prototype of the truncation + matching scheme. All numbers IND (float).
# trace322_R300_ledger.json = ledger v69/v70 scalars of the converged R0 = 300 orbit (A1 .2228, A2 1.445e-3, A3 3.05e-5, A4 3.8e-7, gamma1 3.962e-3, Omega .43923)
set -e; cd "$(dirname "$0")"; export KC=1 TRACE_JSON=trace322_R300_ledger.json OMP_NUM_THREADS=2
python3 probe322.py  > probe322.log            # BS forcing of the street at large s (algebraic, not e^{-gam s})
python3 probe322b.py > probe322b.log           # far field of interior sources: carrier e^{-i th (x-X)} x 1/(x-R0); exterior Born ratios
XB=450,600,900 python3 probe322b.py > probe322b_smallX.log
S=1200 NS=48,96,144,192,256,320 python3 interior322.py > interior322_S1200.log   # spectral onset at n ~ 1.2 th S/2
S=400  NS=48,96 python3 interior322.py > interior322_S400.log
for S in 1200 2400; do n=$((S*320/1200)); for D in zero match; do S=$S NS=$n DTN=$D NO2N=1 python3 interior322.py; done; done
S=2400 NS=640 DTN=match2 NO2N=1 python3 interior322.py; S=1200 NS=320 DTN=match2 NO2N=1 python3 interior322.py
S=3600 NS=960 DTN=match NO2N=1 python3 interior322.py          # reference (~10 min)
S=1200 NS=320 DTN=match NO2N=1 python3 interior322.py
python3 compare322.py > compare322.log                          # truncation error of the interior solution vs reference
python3 ext322.py sol322_S1200_n320_match.npz 2e4 0.25 > ext322.log   # 2-parameter ansatz used AS xbar_ext: Y_ext 1.4e-5 (inadequate)
for H in 0.5 0.25 0.125; do python3 extmarch322.py sol322_S1200_n320_match.npz 5 $H 1e4 2e6; done > extmarch322.log   # two-phase Born march
cp nxi322_S1200_n320_match.npy nxi_it1.npy                       # Schwarz: interior re-solved with the marched exterior moments
S=1200 NS=320 DTN=fixed NXIFILE=nxi_it1.npy NO2N=1 python3 interior322.py && mv sol322_S1200_n320_fixed.npz sol322_S1200_n320_schwarz1.npz
python3 extmarch322.py sol322_S1200_n320_schwarz1.npz 5 0.125 1e4 2e6 >> extmarch322.log
python3 -c "import numpy as np; print('Schwarz |dn| =', abs(np.load('nxi_it1.npy')-np.load('nxi322_S1200_n320_schwarz1.npy')).max())" >> extmarch322.log

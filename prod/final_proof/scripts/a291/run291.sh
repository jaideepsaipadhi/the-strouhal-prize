# 291: group-A Z2/Y budget at R0=300, D 1.47, QT 0, rigorous kappa (282). ~2 min.
K=${PHIK:-1.266552}; S=/root/cyl/prod/final_proof/scripts/a291
CD=$(python3 -c "print(1.451011*$K)"); RW=$(python3 -c "print('%.6f %.6f 0.74 1.334'%(0.382*$K,0.425*$K))")
cd $S && OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 QT=0 CD=$CD ROWS="$RW" python3 chain272.py | grep -E 'b0_A|LOOP|unified fold|Z2_def'
R0V=300 DD=1.47 Z2P=1372.6 BASE23=12.217 python3 comp272.py | tail -1
python3 assemble291.py

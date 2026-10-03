# 282: group-A loop with the rigorous phi->k factor (env PHIK; 272 IND used 1.0326/1.032).  cd and F0r, F1r scaled by PHIK.
# Run: PHIK=1.266553 R0V=300 bash loop282.sh
K=${PHIK:-1.266553}
CD=$(python3 -c "print(1.451011*$K)"); RW=$(python3 -c "print('%.6f %.6f 0.74 1.334'%(0.382*$K,0.425*$K))")
cd /root/cyl/prod/re65 && OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=${PPL_D:-1.47} QT=${QT:-0} VARIANTS=0 CD=$CD ROWS="$RW" python3 agrp_unified.py

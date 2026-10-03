# 301 sensitivity: X-readout inflation XF on LkJ (and hence m2) at R0=300 D=1.47, 297 variant AT levers. Planning only.
K=1.266553; CD=$(python3 -c "print(1.451011*$K)"); RW=$(python3 -c "print('%.6f %.6f 0.74 1.334'%(0.382*$K,0.425*$K))")
cd /root/cyl/prod/final_proof/scripts/a301
for XF in 1 1.5 2 3 4; do echo "=== XF $XF"
 OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 QT=0 CD=$CD ROWS="$RW" D2FAC=1.327080 C0=1.435423 F1=1.441730 IGS=1.354273 EPST=0.019601 XF=$XF \
   python3 chain301.py | grep -E 'b0_A|LOOP|Z2_def' | grep -A1 -E "b0_A|LOOP|unified fold" | grep -v "^--"
done

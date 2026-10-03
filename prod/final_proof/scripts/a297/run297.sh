# 297 item 4: 291 budget rerun at R0=300 with 293 Lemma F2 (b0_A) + 297 tail correction (EPST). ~2 min each.
K=1.266553; S=/root/cyl/prod/final_proof/scripts/a297
CD=$(python3 -c "print(1.451011*$K)"); RW=$(python3 -c "print('%.6f %.6f 0.74 1.334'%(0.382*$K,0.425*$K))")
cd $S
for V in "A0 1.421285 1.427531 1.328238 0" "AT $C0T $F1T $IGST $EPST"; do set -- $V
 echo "=== variant $1 (C0 $2 F1 $3 IGS $4 EPST $5)"
 OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 QT=0 CD=$CD ROWS="$RW" D2FAC=1.327080 C0=$2 F1=$3 IGS=$4 EPST=$5 \
   python3 chain297.py | grep -E 'b0_A|LOOP|loop|unified fold|Z2_def'
done

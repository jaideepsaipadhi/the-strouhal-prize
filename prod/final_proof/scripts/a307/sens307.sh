# 307 planning (float on arb inputs): chain304 with the CERTIFIED AG slope A3K = 2.98477 (ag307 NP 61); M rows stand-in x Mscale; TH = N3(S)/||S||
K=1.266553; CD=$(python3 -c "print(1.451011*$K)"); D2FAC=$(python3 -c "print((0.018611+0.009136)/0.0032540)")
cd /root/cyl/prod/final_proof/scripts/a304
for V in "2.98477 1 1" "2.98477 2 1" "2.98477 1 2" "2.98477 1 3" "2.98477 1 4" "2.98477 1.5 2"; do set -- $V
 RW=$(python3 -c "print('%.6f %.6f 0.74 1.334'%(0.382*$K*$2,0.425*$K*$2))"); CDx=$(python3 -c "print($CD*$2)")
 echo "=== A3K $1 Mscale $2 TH $3"
 OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 QT=0 CD=$CDx ROWS="$RW" D2FAC=$D2FAC C0=1.435423 F1=1.441730 IGS=1.354273 EPST=0 A3K=$1 TH=$3 \
   python3 chain304.py 2>&1 | grep -E "a\(tau0\)|LEVEL2|LOOP|Z2 Z2_par|FAIL|thresh" | sed -E 's/\| levers.*//; s/\(argmax.*tail-ok/tail-ok/'
done

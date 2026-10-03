# 288: group-A loop = 282 loop (PHIK scaling of cd, F0r, F1r) with d2 scaled by env D2FAC (fluxgap.py, point D 1.47 by Lemma M).
# Run: PHIK=1.266553 D2FAC=1.327080 R0V=300 bash loop288.sh
K=${PHIK:-1.266553}; F=${D2FAC:-1.327080}
CD=$(python3 -c "print(1.451011*$K)"); RW=$(python3 -c "print('%.6f %.6f 0.74 1.334'%(0.382*$K,0.425*$K))")
cd /root/cyl/prod/re65 && OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=${PPL_D:-1.47} QT=${QT:-0} VARIANTS=0 CD=$CD ROWS="$RW" D2FAC=$F python3 -c "
import sys; sys.argv=['agrp_unified.py']; s=open('agrp_unified.py').read(); old='d2f = up(d2)*PAD'; assert s.count(old)==1
exec(compile(s.replace(old, old+'*float(os.environ[\"D2FAC\"])'),'agrp_unified.py','exec'))"

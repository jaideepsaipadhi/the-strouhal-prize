# correction of the harmonics 0-2 for the last change of the harmonics 3-5 (dF = xF4 - xF3), with the stored factors of A8
echo 250 > /proc/self/oom_score_adj
. /tmp/w915/c9.sh
export RCF2=6e9,6e10 DMPF=1e99 MF=$W/mA0.npz,$W/mF0.npz
NWU=1 NOLAST=1 NREF=1 FSAVE=$W/keep/A RSAVE= CF=$W/dF.npz cA iter $W/dA1.npz > $W/dA1.log 2>&1 && touch $W/dA1.ok
echo dA1 $(date)

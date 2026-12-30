# matching correction of the harmonics 3-5 for the change of the harmonics 0-2 made by da.sh
echo 250 > /proc/self/oom_score_adj
. /tmp/w915/c9.sh
export DMPF=1e99 MF=$W/mA0.npz,$W/mF0.npz
NOLAST=1 NREF=1 FSAVE=$W/keepF/F RSAVE= CF=$W/dA1_12.npz,$W/dZc.npz cF iter $W/dF2.npz > $W/dF2.log 2>&1 && touch $W/dF2.ok
echo dF2 $(date)

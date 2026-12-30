# steady part of all 35 solutions on 104 intervals (factor from the test run)
echo 250 > /proc/self/oom_score_adj
. /tmp/w915/c9.sh
export RCF2=6e9,6e10 DMPF=1e99 MF=$W/mA.npz,$W/mF.npz
cZ() { RKFILE=$W/rk9Y.npy RM=3e11 KENDS= KB=4 NT=16 python3 cert9.py $1 0 104 1. $2; }
while [ ! -f $W/keep/Z_key.txt ]; do sleep 5; done
NWU=1 NOLAST=1 NREF=2 FSAVE=$W/keep/Z RSAVE=$W/keep/Z1r CF=$W/xA8s.npz,$W/xF4.npz,$W/xD3.npz,$W/xE2.npz cZ iter $W/xZ1.npz > $W/xZ1.log 2>&1 && touch $W/xZ1.ok
echo Z1 $(date)

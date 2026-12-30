# steady part of all 35 solutions on 104 intervals with a sponge outside the wake far out, starting from A8s + Z1
echo 250 > /proc/self/oom_score_adj
. /tmp/w915/c9.sh
export RCF2=6e9,6e10 DMPF=1e99 MF=$W/mA.npz,$W/mF.npz SPONGE=15,3e4,1e5,5e3,6
cZ() { RKFILE=$W/rk9Y.npy RM=3e11 KENDS= KB=4 NT=16 python3 cert9.py $1 0 104 1. $2; }
NWU=1 NOLAST=1 NREF=4 FSAVE=$W/keep/Zs RSAVE=$W/keep/Zsr CF=$W/yA0.npz,$W/xF4.npz,$W/xD3.npz,$W/xE3.npz  cZ iter $W/yZ1.npz > $W/yZ1.log 2>&1 && touch $W/yZ1.ok
echo yZ1 $(date)

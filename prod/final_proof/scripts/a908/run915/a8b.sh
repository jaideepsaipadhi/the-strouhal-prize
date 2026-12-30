# continuation of a8.sh: 3-5, the steady part on 104 intervals, then 6-8 and 9-11
echo 200 > /proc/self/oom_score_adj
. /tmp/w915/c9.sh
export RCF2=6e9,6e10 DMPF=1e99 MF=$W/mA.npz,$W/mF.npz
cZ() { RKFILE=$W/rk9Y.npy RM=3e11 KENDS= KB=4 NT=16 python3 cert9.py $1 0 104 1. $2; }
[ -f $W/xA8.ok ] || { NWU=1 NOLAST=1 NREF=2 FSAVE=$W/keep/A RSAVE=$W/keep/A8r CF=$W/xA7c.npz,$W/xF3.npz,$W/xD2.npz,$W/xE2.npz cA iter $W/xA8.npz > $W/xA8.log 2>&1 && touch $W/xA8.ok; }
echo A8 $(date)
[ -f $W/xF4.ok ] || { NOLAST=1 NREF=1 FSAVE=$W/keepF/F RSAVE=$W/keep/F4r CF=$W/xA8.npz,$W/xF3.npz,$W/xD2.npz,$W/xE2.npz cF iter $W/xF4.npz > $W/xF4.log 2>&1 && touch $W/xF4.ok; }
echo F4 $(date); [ -f $W/xF4.ok ] && rm -f $W/keepF/*
[ -f $W/xZ1.ok ] || { NWU=1 NOLAST=1 NREF=2 FSAVE= RSAVE= CF=$W/xA8.npz,$W/xF4.npz,$W/xD2.npz,$W/xE2.npz cZ iter $W/xZ1.npz > $W/xZ1.log 2>&1 && touch $W/xZ1.ok; }
echo Z1 $(date)
[ -f $W/xD3.ok ] || { NOLAST=1 NREF=1 FSAVE= RSAVE= CF=$W/xA8.npz,$W/xF4.npz,$W/xD2.npz,$W/xE2.npz,$W/xZ1.npz cD iter $W/xD3.npz > $W/xD3.log 2>&1 && touch $W/xD3.ok; }
echo D3 $(date)
[ -f $W/xE3.ok ] || { NOLAST=1 NREF=1 FSAVE= RSAVE= CF=$W/xA8.npz,$W/xF4.npz,$W/xD3.npz,$W/xE2.npz,$W/xZ1.npz cE iter $W/xE3.npz > $W/xE3.log 2>&1 && touch $W/xE3.ok; }
echo E3 $(date)

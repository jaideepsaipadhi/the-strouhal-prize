# t0.sh NAME : harmonic 0 alone, 3 solutions (test of the far field)
. /tmp/w915/c9.sh
export NC=${NC_:-3} NPRE=${NP_:-0} MF=$W/mA.npz,$W/mF.npz NREF=${NR_:-3} FSAVE=$FS_ RSAVE=/tmp/w915/keep/T3 ZDISK=/tmp/w915/z0 DMPF=${DF_:-1e99} DMP=${DM_:-1e-3} DUMPX=$DX_
[ -n "$CRM_" ] && export CRM=$CRM_; [ -n "$RC_" ] && export RCF2=$RC_; [ -n "$PR_" ] && export PRIOR=$PR_
CF= RKFILE=${RK_:-$W/rk9Y.npy} RM=3e11 KENDS= KB=4 NT=16 python3 cert9.py iter 0 52 1. $W/t0_$1.npz > $W/t0_$1.log 2>&1

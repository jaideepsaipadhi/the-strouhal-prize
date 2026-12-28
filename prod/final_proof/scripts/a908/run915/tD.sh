. /tmp/w915/c9.sh; export MF=$W/mA.npz,$W/mF.npz NC=3 NREF=4
c() { RKFILE=$V/rk8.npy RM=9 KENDS=6:8,7:8,8:7.5 KB=6 NT=36 python3 cert9.py iter 6,7,8 52 1. $1; }
for D in $DS; do export DMP=$D DMPR=2,3; echo "DMP $D"; CF=$W/xA1.npz,$W/xF1.npz c $W/tD2.npz 2>&1 | grep "rows by\|solve\|actors\|rror"; done

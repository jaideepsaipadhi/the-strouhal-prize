# 914: as mesh8.sh (913) with 17 harmonics.  gX DOUT WAKEOUT NIT
W=/tmp/w913;Y=/tmp/w914;. /tmp/w909/orb.sh; export PYTHONWARNINGS=ignore PD=11 NQ=${NQ7:-10} RCMAP=-1 R0=1 FIXK=0 CHK=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 KXO=${KU:-17}
unset START PROJ FROM WAKE0 TAILS CORR CORR2 ROWIN ROWOUT NPAR ABS
gA() { NPAR=9 RKFILE=$W/rk8A.npy RM=5600 KENDS=0:4000,1:2600,2:1100 KB=4 NT=16 python3 ${PROG:-orb9.py} 2 52 1. $3 $1 $2 2800; }
gF() { RKFILE=$W/rk8.npy RM=720 KENDS=3:700,4:470,5:355 KB=6 NT=28 python3 ${PROG:-orb9.py} 3,4,5 52 1. $3 $1 $2; }
gD() { RKFILE=$W/rk8.npy RM=290 KENDS=6:275,7:235,8:200 KB=6 NT=36 python3 ${PROG:-orb9.py} 6,7,8 52 1. $3 $1; }
gE() { RKFILE=$W/rk8.npy RM=172 KENDS=9:160,10:140,11:125 KB=6 NT=44 python3 ${PROG:-orb9.py} 9,10,11 52 1. $3 $1; }
gT() { RKFILE=$W/rk8.npy RM=126 KENDS=12:115,13:105,14:95 KB=6 NT=56 python3 ${PROG:-orb9.py} 12,13,14 52 1. $3 $1; }
gU() { RKFILE=$W/rk8.npy RM=100 KENDS=15:92,16:85,17:78 KB=6 NT=64 python3 ${PROG:-orb9.py} 15,16,17 52 1. $3 $1; }
gZ() { NPAR=9 RKFILE=$Y/rkZ.npy RM=5600 KENDS=0:4500 KB=1 NT=16 python3 ${PROG:-orb9.py} 0, 104 1. $3 $1 $2 2800; }     # harmonic 0 alone, 104 angular intervals
gB() { RKFILE=$W/rk8A.npy RM=5600 KENDS=1:2600,2:1100 KB=4 NT=16 python3 ${PROG:-orb9.py} 1,2 52 1. $3 $1 $2; }
gY() { NPAR=9 RKFILE=$Y/rkZ2.npy RM=20183 KENDS=0:18800 KB=1 NT=16 python3 ${PROG:-orb9.py} 0, 104 1. $3 $1 $2 2800; }     # harmonic 0 alone: coarser in r far out, out to 2e4
gX() { NPAR=9 RKFILE=$Y/rkZ3.npy RM=202000 KENDS=0:182000 KB=1 NT=16 python3 ${PROG:-orb9.py} 0, 104 1. $3 $1 $2 2800; }     # harmonic 0 out to 2e5
gC() { NPAR=9 RKFILE=$Y/rkC.npy RM=5600 KENDS=0:4000,1:2600,2:1100 KB=4 NT=16 python3 ${PROG:-orb9.py} 2 26 1. $3 $1 $2 2800; }     # joint correction of harmonics 0,1,2 on a coarse mesh (every second knot, 26 angular intervals)
gG() { RKFILE=$W/rk8A.npy RM=720 KENDS=3:700,4:470,5:355 KB=6 NT=28 python3 ${PROG:-orb9.py} 3,4,5 26 1. $3 $1 $2; }     # correction of harmonics 3-5, every second knot, 26 angular intervals

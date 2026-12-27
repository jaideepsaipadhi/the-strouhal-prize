# approximate solutions on the meshes of mesh8.sh (steady part out to 3e6).   cA|cF|cD|cE MODE OUT ; env WAKE, OTH = files of the orbit
W=/tmp/w913;. /tmp/w909/orb.sh; export PYTHONWARNINGS=ignore PD=11 NQ=${NQ7:-10} RCMAP=-1 R0=1 FIXK=0 CHK=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 KXO=${KU:-11}
unset START PROJ FROM WAKE0 TAILS CORR CORR2 ROWIN ROWOUT NPAR
export WAKE=${WS:-$W/ws4.npz} OTH=${ORB9:-$W/a2.npz,$W/f2.npz,$W/d2.npz,$W/e2.npz}
O7=/tmp/w909/vA.npz,/tmp/w909/vL.npz,/tmp/w909/vG.npz,/tmp/w909/vF.npz,/tmp/w909/vD.npz,/tmp/w909/vX0.npz,/tmp/w909/vY.npz
cA() { RKFILE=$W/rk8X.npy RM=3e6 KENDS=1:2600,2:1100 KB=4 NT=16 python3 cert9.py $1 2 52 1. $2; }
cF() { RKFILE=$W/rk8.npy RM=720 KENDS=3:700,4:470,5:355 KB=6 NT=28 python3 cert9.py $1 3,4,5 52 1. $2; }
cD() { RKFILE=$W/rk8.npy RM=290 KENDS=6:275,7:235,8:200 KB=6 NT=36 python3 cert9.py $1 6,7,8 52 1. $2; }
cE() { RKFILE=$W/rk8.npy RM=172 KENDS=9:160,10:140,11:125 KB=6 NT=44 python3 cert9.py $1 9,10,11 52 1. $2; }

# approximate solutions for the orbit of 914 on the meshes of mesh8.sh (steady part out to 3e6).   cA|cF|cD|cE MODE OUT ; env WAKE, OTH = files of the orbit
W=/tmp/w915;V=/tmp/w913;Y=/tmp/w914;. /tmp/w909/orb.sh; export PYTHONWARNINGS=ignore PD=11 NQ=${NQ7:-10} RCMAP=-1 R0=1 FIXK=0 CHK=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 KXO=${KU:-11}
unset START PROJ FROM WAKE0 TAILS CORR CORR2 ROWIN ROWOUT NPAR
export WAKE=$Y/ws27.npz OTH=$Y/y6f.npz,$Y/b4.npz,$Y/f5.npz,$Y/d4.npz,$Y/e4.npz,$Y/c3.npz,$Y/g1.npz
O7=/tmp/w909/vA.npz,/tmp/w909/vL.npz,/tmp/w909/vG.npz,/tmp/w909/vF.npz,/tmp/w909/vD.npz,/tmp/w909/vX0.npz,/tmp/w909/vY.npz
cA() { RKFILE=$W/rk9Y.npy RM=3e11 KENDS=1:2600,2:1100 KB=4 NT=16 python3 cert9.py $1 2 52 1. $2; }
cF() { RKFILE=$V/rk8.npy RM=720 KENDS=3:700,4:470,5:355 KB=6 NT=28 python3 cert9.py $1 3,4,5 52 1. $2; }
cD() { RKFILE=$V/rk8.npy RM=290 KENDS=6:275,7:235,8:200 KB=6 NT=36 python3 cert9.py $1 6,7,8 52 1. $2; }
cE() { RKFILE=$V/rk8.npy RM=172 KENDS=9:160,10:140,11:125 KB=6 NT=44 python3 cert9.py $1 9,10,11 52 1. $2; }
export CRM=3e9 CBE=3                                                       # explicit wake parts of the solutions: switched on where the wake has become as wide as the functionals (their width squared / 4 nu)
export ZDISK=/tmp/w915/z DMP=1e-3 DMPR=60,200 RCF2=6e9,8e10                                      # factors in double precision on disk ; damping of the shortest waves (matrix only) ; range of the fit of the explicit constants

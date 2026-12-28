cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
Y=/tmp/w914
export ZF=$Y/y6s.npz WS=$Y/ws27.npz FF=$Y/i_f5.npz CF=,$Y/c3.npz,$Y/g1.npz T=2
( . $Y/env.sh; export OMP_NUM_THREADS=2; LDB=1 M=16 RMAX=202000 GEOC=$Y/geoM16.npz python3 rows914.py $Y/rt7.npz > $Y/rt7.log 2>&1 )
( . $Y/mesh9.sh; export WAKE=$Y/ws27.npz START=$Y/y6s.npz OTH=$Y/b4.npz,$Y/f5.npz,$Y/d4.npz,$Y/e4.npz,$Y/t4.npz,$Y/u4.npz,$Y/c3.npz,$Y/g1.npz ROWIN=$Y/rt7.npz; NPAR=9 RKFILE=$Y/rkZ3.npy RM=202000 KENDS=0:182000 KB=1 NT=16 python3 orb9.py 0, 104 1. 1 $Y/y6.npz '' 2800 > $Y/y6.log 2>&1 )
echo done > $Y/s26.done

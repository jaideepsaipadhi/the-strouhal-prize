# xruns2.sh TAG [ROT] : norms (xn17.py) of the final solutions, all radial ranges
export MESH_=/tmp/w915/rkR3.npy GEOM=/tmp/w915/geoR12c.npz CERT=/tmp/w915/tA.npz,/tmp/w915/tF.npz,/tmp/w915/tD.npz,/tmp/w915/tE.npz,/tmp/w915/tZ.npz; . /tmp/w915/envr.sh; export WAKE=/tmp/w915/ws28.npz TANA=/tmp/w917/tails28.npz OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${T3:-2}
echo 930 > /proc/self/oom_score_adj; [ -n "$2" ] && export ROT=$2; cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
a=1; for b in 6 12 20 30 42 55 70 90 120 160 220 300 420 600 900 1500 2600; do o=/tmp/w917/n/$1_$a.npz; [ -f $o ] || R0=$a R1=$b nice -n 3 python3 xn17.py $o 2>&1 | tail -1; a=$b; done
o=/tmp/w917/n/$1_2600.npz; [ -f $o ] || R0=2600 R1=12441 NT=1 nice -n 3 python3 xn17.py $o 2>&1 | tail -1; o=/tmp/w917/n/$1_12441.npz; [ -f $o ] || R0=12441 R1=2.1e11 NT=1 nice -n 3 python3 xn17.py $o 2>&1 | tail -1; echo XDONE

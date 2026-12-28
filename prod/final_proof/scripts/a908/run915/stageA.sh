# condition (A) for all fields (floating point) with the orbit of 914 and the smooth functionals.   stageA.sh TAG ; env NTH ETA
T=${NTH:-2}; TAG=$1; et=${ETA:-.3}; . /tmp/w915/envA.sh; export ETA=$et FUN=$MODEG RESL=1; p=$X/A_$TAG
KB=8 RB=48 SAVE=${p}_48.npz python3 cell2.py 3 1 > ${p}_1.log 2>&1
KB=8 RA=48 RB=120 LOAD=${p}_48.npz SAVE=${p}_120.npz python3 cell2.py 3 1 > ${p}_2.log 2>&1
KB=8 RA=120 RB=400 LOAD=${p}_120.npz SAVE=${p}_400.npz python3 cell2.py 3 1 > ${p}_3.log 2>&1
HR='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,9,14,1e7' KB=3 RA=400 RB=1050 LOAD=${p}_400.npz SAVE=${p}_1050.npz python3 cell2.py 3 1 > ${p}_4.log 2>&1
HR='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,60,150,4e7' KB=1 TXL=1e9 CHI=1e7,1e9 RA=1050 RB=1e9 LOAD=${p}_1050.npz SAVE=${p}_K.npz python3 cell2.py 3 1 > ${p}_5.log 2>&1
python3 final9.py ${p}_K.npz 173:0.7,1.05:0.3 > ${p}_6.log 2>&1
echo done > ${p}.done

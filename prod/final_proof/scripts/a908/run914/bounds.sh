# guaranteed bounds of all harmonics ; TAG = name of the logs
. /tmp/w914/env.sh; export T=2 OMP_NUM_THREADS=2 GEOC=/tmp/w914/geoM16.npz M=16
b() { python3 rig9.py $1 > /tmp/w914/$TAG.$2.log 2>&1; }
for x in ${LIST:-0 1 2 3 4 6 9 12 15}; do case $x in
0) LDB=1 RMAX=202000 b 0 0;; 1) RMAX=202000 b 1 1;; 2) RMAX=202000 b 2 2;; 3) RMAX=202000 b 3 3;; 4) RMAX=2600 b 4,5 4;; 6) RMAX=2600 b 6,7,8 6;; 9) RMAX=2600 b 9,10,11 9;; 12) RMAX=2600 b 12,13,14 12;; 15) RMAX=2600 b 15,16,17 15;; esac; done
echo done > /tmp/w914/$TAG.done

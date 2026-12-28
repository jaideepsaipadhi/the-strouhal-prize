cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
Y=/tmp/w914
while [ ! -f $Y/s23.done ]; do sleep 2; done
python3 filter914.py $Y/y5.npz $Y/y5f.npz 1000 2000 8 > $Y/filter5.log 2>&1
export WS=$Y/ws27.npz ZF=$Y/y5f.npz FF=$Y/i_f5.npz CF=,$Y/c2.npz,$Y/g1.npz T=2
. $Y/env.sh
OMP_NUM_THREADS=2 python3 absorb.py $WS $Y/i 0:$Y/y5f.npz 1:$Y/b4.npz 2:$Y/b4.npz 3:$Y/f5.npz > $Y/absorb27.log 2>&1
python3 far9.py $WS 199297 > $Y/far27.log 2>&1
M=16 LDB=1 python3 ends914.py > $Y/ends27.log 2>&1
rm -f $Y/geoM16.npz
TAG=B4 LIST="1 0 3 2 4 6 9 12 15" bash $Y/bounds.sh
python3 sum914.py $Y/B4 $Y/far27.log $Y/ends27.log > $Y/B4.sum 2>&1

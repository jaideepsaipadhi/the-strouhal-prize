cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
Y=/tmp/w914
while [ ! -f $Y/s26.done ]; do sleep 2; done
python3 filter914.py $Y/y6.npz $Y/y6f.npz 800 1500 8 > $Y/filter6.log 2>&1
export WS=$Y/ws27.npz ZF=$Y/y6f.npz FF=$Y/i_f5.npz CF=,$Y/c3.npz,$Y/g1.npz T=2
. $Y/env.sh
TAG=B5 LIST="0 3 1 2 4 6 9 12 15" bash $Y/bounds.sh
python3 sum914.py $Y/B5 $Y/far27.log $Y/ends27.log > $Y/B5.sum 2>&1

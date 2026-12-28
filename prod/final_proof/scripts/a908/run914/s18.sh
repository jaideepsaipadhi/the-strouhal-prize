# coarse corrections in turn: 3-5, then 0-2
. /tmp/w914/mesh9.sh
FINE=$Y/y4f.npz,$Y/b4.npz,$Y/f4.npz,$Y/d4.npz,$Y/e4.npz,$Y/t4.npz,$Y/u4.npz
export WAKE=$Y/ws23.npz OTH=$FINE,$Y/c1.npz
gG $Y/g1.npz $Y/ws24.npz 1 > $Y/g1.log 2>&1
export WAKE=$Y/ws24.npz OTH=$FINE,$Y/g1.npz START=$Y/c1.npz
gC $Y/c2.npz $Y/ws25.npz 1 > $Y/c2.log 2>&1
echo done > $Y/s18.done

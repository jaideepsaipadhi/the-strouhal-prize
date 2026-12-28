. /tmp/w914/mesh9.sh
B=$Y/b4.npz;F=$Y/f4.npz;D=$Y/d4.npz;E=$Y/e4.npz;T=$Y/t4.npz;U=$Y/u4.npz;export WAKE=$Y/ws20.npz
export START=$Y/y1.npz OTH=$B,$F,$D,$E,$T,$U
ROWIN=$Y/rt1.npz gY $Y/y2.npz $Y/ws21.npz 1 > $Y/y2.log 2>&1
echo done > $Y/s14.done

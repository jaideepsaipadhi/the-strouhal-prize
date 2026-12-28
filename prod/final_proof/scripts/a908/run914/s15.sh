. /tmp/w914/mesh9.sh
B=$Y/b4.npz;F=$Y/f4.npz;D=$Y/d4.npz;E=$Y/e4.npz;T=$Y/t4.npz;U=$Y/u4.npz;export WAKE=$Y/ws21.npz
export START=$Y/y2.npz OTH=$B,$F,$D,$E,$T,$U
ROWIN=$Y/rt3.npz gY $Y/y3.npz - 1 > $Y/y3.log 2>&1
echo done > $Y/s15.done

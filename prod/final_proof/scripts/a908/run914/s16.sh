. /tmp/w914/mesh9.sh
B=$Y/b4.npz;F=$Y/f4.npz;D=$Y/d4.npz;E=$Y/e4.npz;T=$Y/t4.npz;U=$Y/u4.npz;export WAKE=$Y/ws21.npz
export START=$Y/y3x.npz OTH=$B,$F,$D,$E,$T,$U
ROWIN=$Y/rt4.npz gX $Y/y4.npz - 1 > $Y/y4.log 2>&1
echo done > $Y/s16.done

. /tmp/w914/mesh9.sh
while [ ! -f $Y/s12a.done ]; do sleep 2; done
pkill -f s12.sh; pkill -f watch.sh; pkill -f "python3 orb9"; sleep 1
B=$Y/b4.npz;F=$Y/f4.npz;D=$Y/d4.npz;E=$Y/e4.npz;T=$Y/t4.npz;U=$Y/u4.npz;R=$Y/rows.npz;export WAKE=$Y/ws9.npz
export START=$Y/y0.npz OTH=$B,$F,$D,$E,$T,$U
NQ=12 ROWOUT=$R gY /dev/null - 0 > $Y/y1.log 2>&1; ROWIN=$R gY $Y/y1.npz $Y/ws20.npz 1 >> $Y/y1.log 2>&1
echo done > $Y/s13.done

# 914: sweep over all groups after harmonic 0 on the finer mesh
. /tmp/w914/mesh9.sh
while pgrep -f z1.sh > /dev/null; do sleep 3; done
Z=$Y/z1.npz;B=$Y/b3.npz;F=$W/f2.npz;D=$W/d2.npz;E=$W/e2.npz;T=$W/t2.npz;U=$Y/u1.npz;R=$Y/rows.npz;export WAKE=$Y/ws7.npz
pass() { # group start others out wakeout
export START=$2 OTH=$3
NQ=12 ROWOUT=$R $1 /dev/null - 0 > $4.log 2>&1; ROWIN=$R $1 $4.npz $5 1 >> $4.log 2>&1; }
pass gB $B $Z,$F,$D,$E,$T,$U $Y/b4 $Y/ws8.npz; B=$Y/b4.npz; export WAKE=$Y/ws8.npz
pass gF $F $Z,$B,$D,$E,$T,$U $Y/f4 $Y/ws9.npz; F=$Y/f4.npz; export WAKE=$Y/ws9.npz
pass gD $D $Z,$B,$F,$E,$T,$U $Y/d4 -; D=$Y/d4.npz
pass gE $E $Z,$B,$F,$D,$T,$U $Y/e4 -; E=$Y/e4.npz
pass gT $T $Z,$B,$F,$D,$E,$U $Y/t4 -; T=$Y/t4.npz
pass gU $U $Z,$B,$F,$D,$E,$T $Y/u4 -; U=$Y/u4.npz
echo done > $Y/s12a.done
pass gZ $Z $B,$F,$D,$E,$T,$U $Y/z5 $Y/ws10.npz; Z=$Y/z5.npz; export WAKE=$Y/ws10.npz
echo done > $Y/s12b.done
pass gB $B $Z,$F,$D,$E,$T,$U $Y/b5 $Y/ws11.npz; B=$Y/b5.npz; export WAKE=$Y/ws11.npz
pass gF $F $Z,$B,$D,$E,$T,$U $Y/f5 $Y/ws12.npz
echo done > $Y/s12.done

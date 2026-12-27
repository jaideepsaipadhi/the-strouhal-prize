# 914: second sweep, with harmonics 15-17; one pass of every group with accurate rows
. /tmp/w914/mesh9.sh
export WAKE=$W/ws4.npz;A=$W/a2.npz;F=$W/f2.npz;D=$W/d2.npz;E=$W/e2.npz;T=$W/t2.npz;R=$Y/rows.npz
pass() { # group start others out wakeout
export START=$2 OTH=$3; if [ "$2" = "-" ]; then unset START; fi
NQ=12 ROWOUT=$R $1 /dev/null - 0 > $4.log 2>&1; ROWIN=$R $1 $4.npz $5 1 >> $4.log 2>&1; }
pass gU - $A,$F,$D,$E,$T $Y/u1 -
U=$Y/u1.npz
pass gA $A $F,$D,$E,$T,$U $Y/a3 $Y/ws5.npz; A=$Y/a3.npz; export WAKE=$Y/ws5.npz
pass gF $F $A,$D,$E,$T,$U $Y/f3 $Y/ws6.npz; F=$Y/f3.npz; export WAKE=$Y/ws6.npz
pass gD $D $A,$F,$E,$T,$U $Y/d3 -; D=$Y/d3.npz
pass gE $E $A,$F,$D,$T,$U $Y/e3 -; E=$Y/e3.npz
pass gT $T $A,$F,$D,$E,$U $Y/t3 -; T=$Y/t3.npz
pass gU $U $A,$F,$D,$E,$T $Y/u3 -
echo done > $Y/s9.done

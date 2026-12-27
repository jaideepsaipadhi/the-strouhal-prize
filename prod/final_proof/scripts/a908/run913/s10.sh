# 914: harmonic 0 with the second kind of explicit part (low terms of the wake from r ~ 45 on); then the sweep over the other groups
. /tmp/w914/mesh9.sh
A=$Y/a3.npz;F=$W/f2.npz;D=$W/d2.npz;E=$W/e2.npz;T=$W/t2.npz;U=$Y/u1.npz;R=$Y/rows.npz
pass() { # group start others out wakeout
export START=$2 OTH=$3; if [ "$2" = "-" ]; then unset START; fi
NQ=12 ROWOUT=$R $1 /dev/null - 0 > $4.log 2>&1; ROWIN=$R $1 $4.npz $5 1 >> $4.log 2>&1; }
while [ ! -f $Y/u1.npz ] || ! grep -q ALLDONE <(tail -n 1 $Y/u1.log); do sleep 3; done
export WAKE=$Y/wn4.npz
FROM=$W/a2.npz WAKE0=$W/ws4.npz gA $Y/pa3.npz - -1 > $Y/pa3.log 2>&1
pass gA $Y/pa3.npz $F,$D,$E,$T,$U $Y/a3 $Y/ws5.npz; export WAKE=$Y/ws5.npz
echo done > $Y/s10a.done
pass gF $F $A,$D,$E,$T,$U $Y/f3 $Y/ws6.npz; F=$Y/f3.npz; export WAKE=$Y/ws6.npz
pass gD $D $A,$F,$E,$T,$U $Y/d3 -; D=$Y/d3.npz
pass gE $E $A,$F,$D,$T,$U $Y/e3 -; E=$Y/e3.npz
pass gT $T $A,$F,$D,$E,$U $Y/t3 -; T=$Y/t3.npz
pass gU $U $A,$F,$D,$E,$T $Y/u3 -
echo done > $Y/s10.done

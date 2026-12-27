. /tmp/w913/mesh8.sh
export WAKE=$W/ws2.npz
FROM=$W/a1.npz gA $W/pa.npz - -1 > $W/pa.log 2>&1
FROM=$W/f1.npz gF $W/pf.npz - -1 > $W/pf.log 2>&1
FROM=$W/d1.npz gD $W/pd.npz - -1 > $W/pd.log 2>&1
FROM=$W/e1.npz gE $W/pe.npz - -1 > $W/pe.log 2>&1
FROM=$W/t1.npz gT $W/pt.npz - -1 > $W/pt.log 2>&1
R=$W/rows.npz
export START=$W/pa.npz OTH=$W/pf.npz,$W/pd.npz,$W/pe.npz,$W/pt.npz
NQ=12 ROWOUT=$R gA /dev/null - 0 > $W/a2.log 2>&1; ROWIN=$R gA $W/a2.npz $W/ws3.npz 1 >> $W/a2.log 2>&1
export WAKE=$W/ws3.npz START=$W/pf.npz OTH=$W/a2.npz,$W/pd.npz,$W/pe.npz,$W/pt.npz
NQ=12 ROWOUT=$R gF /dev/null - 0 > $W/f2.log 2>&1; ROWIN=$R gF $W/f2.npz $W/ws4.npz 1 >> $W/f2.log 2>&1
export WAKE=$W/ws4.npz START=$W/pd.npz OTH=$W/a2.npz,$W/f2.npz,$W/pe.npz,$W/pt.npz
NQ=12 ROWOUT=$R gD /dev/null - 0 > $W/d2.log 2>&1; ROWIN=$R gD $W/d2.npz - 1 >> $W/d2.log 2>&1
export START=$W/pe.npz OTH=$W/a2.npz,$W/f2.npz,$W/d2.npz,$W/pt.npz
NQ=12 ROWOUT=$R gE /dev/null - 0 > $W/e2.log 2>&1; ROWIN=$R gE $W/e2.npz - 1 >> $W/e2.log 2>&1
export START=$W/pt.npz OTH=$W/a2.npz,$W/f2.npz,$W/d2.npz,$W/e2.npz
NQ=12 ROWOUT=$R gT /dev/null - 0 > $W/t2.log 2>&1; ROWIN=$R gT $W/t2.npz - 1 >> $W/t2.log 2>&1
echo done > $W/o8.done

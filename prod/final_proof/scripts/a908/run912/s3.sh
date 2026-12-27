. /tmp/w912/mesh3.sh; O=$W/A2.npz,$W/F2.npz,$W/D2.npz,$W/E2.npz,$W/T2.npz; export WK=$W/wS.npz WK0=$W/wA2.npz
export FROM=$O
KXO=10 gA $W/a0.npz $W/ws0.npz 0 > $W/a0.log 2>&1
KXO=11 gF $W/f0.npz 0 > $W/f0.log 2>&1
KXO=11 gD $W/d0.npz 0 > $W/d0.log 2>&1
gE $W/e0.npz 0 > $W/e0.log 2>&1
gT $W/t0.npz 0 > $W/t0.log 2>&1
unset FROM WK0
START=$W/a0.npz OTH=$W/f0.npz,$W/d0.npz,$W/e0.npz KXO=10 gA $W/a1.npz $W/ws1.npz 1 > $W/a1.log 2>&1
export WK=$W/ws1.npz
START=$W/f0.npz OTH=$W/a1.npz,$W/d0.npz,$W/e0.npz KXO=11 gF $W/f1.npz 1 > $W/f1.log 2>&1
START=$W/d0.npz OTH=$W/a1.npz,$W/f1.npz,$W/e0.npz,$W/t0.npz KXO=12 gD $W/d1.npz 1 > $W/d1.log 2>&1
START=$W/e0.npz OTH=$W/a1.npz,$W/f1.npz,$W/d1.npz,$W/t0.npz gE $W/e1.npz 1 > $W/e1.log 2>&1
START=$W/t0.npz OTH=$W/a1.npz,$W/f1.npz,$W/d1.npz,$W/e1.npz gT $W/t1.npz 1 > $W/t1.log 2>&1
echo done > $W/s3.done

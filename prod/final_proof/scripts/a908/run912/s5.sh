. /tmp/w912/mesh4.sh; export PYTHONWARNINGS=ignore
export WK=$W/ws1.npz
FROM=$W/a1.npz OTH=$W/f1.npz,$W/d1.npz,$W/e1.npz KXO=10 gA $W/a2.npz $W/ws2.npz 1 > $W/a2.log 2>&1
export WK=$W/ws2.npz
FROM=$W/f1.npz OTH=$W/a2.npz,$W/d1.npz,$W/e1.npz KXO=11 gF $W/f2.npz $W/ws3.npz 1 > $W/f2.log 2>&1
export WK=$W/ws3.npz
FROM=$W/d1.npz OTH=$W/a2.npz,$W/f2.npz,$W/e1.npz,$W/t1.npz KXO=12 gD $W/d2.npz 1 > $W/d2.log 2>&1
FROM=$W/e1.npz OTH=$W/a2.npz,$W/f2.npz,$W/d2.npz,$W/t1.npz gE $W/e2.npz 1 > $W/e2.log 2>&1
START=$W/t1.npz OTH=$W/a2.npz,$W/f2.npz,$W/d2.npz,$W/e2.npz gT $W/t2.npz 1 > $W/t2.log 2>&1
echo done > $W/s5.done

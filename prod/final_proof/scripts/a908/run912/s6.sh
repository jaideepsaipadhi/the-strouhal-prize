while [ ! -f /tmp/w912/s5.done ]; do sleep 5; done
. /tmp/w912/mesh4.sh; export PYTHONWARNINGS=ignore
export WK=$W/ws3.npz
START=$W/a2.npz OTH=$W/f2.npz,$W/d2.npz,$W/e2.npz KXO=10 gA $W/a3.npz $W/ws4.npz 1 > $W/a3.log 2>&1
echo done > $W/s6.done

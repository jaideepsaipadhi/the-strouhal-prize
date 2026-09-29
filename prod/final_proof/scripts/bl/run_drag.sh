for s in o40 zero o24; do for N in 16 18 20 22 24 26 28 30 32 36 40; do timeout 900 python3 bl_drag_loop.py $s $N 2>&1 | grep RES; done; done
for N in 16 20 24 28 32 36 40; do timeout 900 python3 bl_drag_loop.py o40 $N 49 2>&1 | grep RES; done

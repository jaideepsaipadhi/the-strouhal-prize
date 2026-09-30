while read F0 F1 B0 L; do OMP_NUM_THREADS=1 python3 tg248.py $F0 $F1 $B0 $L; done

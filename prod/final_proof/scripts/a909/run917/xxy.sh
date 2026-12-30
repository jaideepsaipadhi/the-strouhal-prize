echo 940 > /proc/self/oom_score_adj
D=/tmp/w917; N=xxy; B=$D/R_$N; export ETAX=.991 KGPX=2e-4,2e-4 XY=1.7,250 XX=1 KIND=s KS=0 CACHE=$D/cache WTAB=$D/W_xy.npz; mkdir -p $B
for s in 1 2 3 4 5; do mkdir -p $B/$s; (bash $D/mrun.sh $s a 0/2 $B/$s & bash $D/mrun.sh $s a 1/2 $B/$s & wait); echo "$N stage $s cells done $(date)"; done
L=; for s in 1 2 3 4 5; do rm -f $B/S$s.npz; LOAD=$L SAVE=$B/S$s.npz bash $D/mrun.sh $s a run $B/$s; [ -f $B/S$s.npz ] || { echo "$N: elimination stopped in stage $s: $(tail -1 $B/$s/run_$s.log | cut -c1-200)"; exit; }; L=$B/S$s.npz; done
LOAD=$B/S5.npz bash $D/mrun.sh 5 a final $B/5; echo "$N: $(tail -1 $B/5/final.log)"; echo "$N finished $(date)"

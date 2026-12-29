# srun.sh NAME : all cells and the elimination of the steady form with the weights W_NAME.npz ; cells beyond the table of weights are shared
echo 940 > /proc/self/oom_score_adj
N=$1; FARD=/tmp/w917/far5; case $N in box*) export TH0=0,.175,.35,.525,.7,.875,1.05,1.225,1.4,1.6,1.8,2.,2.2,2.425,2.65,2.89579632679,3.14159265358979; FARD=/tmp/w917/R_boxa/5; FARL=7.1e5; [ $N = boxa ] && FARL=1e30;; esac; [ $N = xy ] && export ETAX=.991 KGPX=2e-4,2e-4 XY=1.6,250 FARL=1e30; export KIND=s WTAB=/tmp/w917/W_$N.npz KS=${KS:-0} CACHE=/tmp/w917/cache; B=/tmp/w917/R_$N; mkdir -p $B
for s in ${STAGES:-1 2 3 4 5}; do
 [ $s = 5 ] && { mkdir -p $B/5; for f in $FARD/c_*.npz; do [ -f $f ] && awk -v n=$(basename $f .npz | cut -c3-) -v l=${FARL:-6.6e5} 'BEGIN{exit !(n+0>l+0)}' && ln -f $f $B/5/; done; }
 for t in 1 2 3 4; do bash /tmp/w917/mrun.sh $s a 0/1 $B/$s; grep -q ALLDONE $B/$s/log_$s.0 && break; echo "again $N $s $(date)"; sleep 30; done
 echo "$N stage $s cells done $(date)"
done
L=; for s in 1 2 3 4 5; do LOAD=$L SAVE=$B/S$s.npz bash /tmp/w917/mrun.sh $s a run $B/$s; [ -f $B/S$s.npz ] || { echo "$N: elimination stopped in stage $s: $(tail -1 $B/$s/run_$s.log | cut -c1-200)"; exit; }; L=$B/S$s.npz; done
LOAD=$B/S5.npz bash /tmp/w917/mrun.sh 5 a final $B/5; tail -1 $B/5/final.log
echo "$N finished $(date)"

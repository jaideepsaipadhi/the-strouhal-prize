echo 940 > /proc/self/oom_score_adj
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; D=/tmp/w917; F="$D/f3_1a.npz $D/f3_1b.npz $D/f3_2a.npz $D/f3_2b.npz $D/f3_3a.npz $D/f2_4a.npz $D/f2_5a.npz $D/f2_5b.npz"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
S=0,.175,.35,.525,.7,.875,1.05,1.225,1.4,1.6,1.8,2.,2.2,2.425,2.65,2.89579632679,3.0187,3.0802
[ -f $D/W_boxeta3.npz ] || SPLITTH=$S SPL=.8 T=R:1400,T11:24700,T11y:273,a:1.1e7,da:22,db:1.43,b:5.1e5 python3 w917.py eta $D/W_boxeta3.npz $F > $D/boxeta3_w.log 2>&1
export TH0=0,.175,.35,.525,.7,.875,1.05,1.225,1.4,1.6,1.8,2.,2.2,2.425,2.65,2.89579632679,3.0187,3.0802,3.14159265358979 KIND=s KS=0 CACHE=$D/cache
N=boxeta3; B=$D/R_$N; mkdir -p $B/5
for s in 1 2 3 4; do mkdir -p $B/$s; (WTAB=$D/W_$N.npz bash $D/mrun.sh $s a 0/2 $B/$s & WTAB=$D/W_$N.npz bash $D/mrun.sh $s a 1/2 $B/$s & wait); echo "$N stage $s cells done $(date)"; done
(WTAB=$D/W_$N.npz bash $D/mrun.sh 5 a 0/2 $B/5 & WTAB=$D/W_$N.npz bash $D/mrun.sh 5 a 1/2 $B/5 & wait); echo "$N stage 5 cells done $(date)"
L=; export WTAB=$D/W_$N.npz; for s in 1 2 3 4 5; do rm -f $B/S$s.npz; LOAD=$L SAVE=$B/S$s.npz bash $D/mrun.sh $s a run $B/$s; [ -f $B/S$s.npz ] || { echo "$N: elimination stopped in stage $s: $(tail -1 $B/$s/run_$s.log | cut -c1-200)"; exit; }; L=$B/S$s.npz; done
LOAD=$B/S5.npz bash $D/mrun.sh 5 a final $B/5; echo "$N: $(tail -1 $B/5/final.log)"; echo "$N finished $(date)"

# form V: all cells and the elimination
echo 950 > /proc/self/oom_score_adj
D=/tmp/w917; cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; F="$D/f3_1a.npz $D/f3_1b.npz $D/f3_2a.npz $D/f3_2b.npz $D/f3_3a.npz $D/f2_4a.npz $D/f2_5a.npz $D/f2_5b.npz"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
[ -f $D/W_V28.npz ] || SUB=2,4 DEG=3 T="KS:.028" python3 w917.py osc $D/W_V28.npz $F > $D/wv28.log 2>&1
# The weights Waa, Wbb of this form contain only the harmonics 6 and higher of the flow, and these are zero for r > 275. The numbers up to 1.1e-9 in W_V28.npz for larger r are the allowance for rounding errors; they are set to zero for r > 726.
[ -f $D/W_V28z.npz ] || python3 -c "import numpy as np;z=dict(np.load('$D/W_V28.npz'));z['P'][z['t'][:,0]>726.]=0;np.savez('$D/W_V28z.npz',**z)"
export KIND=v KS=.028 WTAB=$D/W_V28z.npz THR=2.1e5,2.1e7; unset CACHE; B=$D/R_V; mkdir -p $B
one() { mkdir -p $B/$1; bash $D/mrun.sh $1 $2 $3 $B/$1; }
case $1 in
 cells) P=$2
  one 5 a $P; echo "V 5 $P $(date)"; one 4 a $P; echo "V 4 $P $(date)"; one 3 a $P; echo "V 3 $P $(date)"; RR=75,1e9 one 2 a $P; RR=0,75 one 2 b $P; echo "V 2 $P $(date)"; RR=8.3,1e9 one 1 b $P; RR=0,8.3 one 1 a $P; echo "V 1 $P $(date)";;
 run) export T2=2; L=; for s in 1 2 3 4 5; do rm -f $B/S$s.npz; LOAD=$L SAVE=$B/S$s.npz bash $D/mrun.sh $s a run $B/$s; [ -f $B/S$s.npz ] || { echo "V: elimination stopped in stage $s: $(tail -1 $B/$s/run_$s.log | cut -c1-200)"; exit; }; L=$B/S$s.npz; done
  LOAD=$B/S5.npz bash $D/mrun.sh 5 a final $B/5; echo "V: $(tail -1 $B/5/final.log)";;
esac

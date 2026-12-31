echo 970 > /proc/self/oom_score_adj; renice -n 5 $$ >/dev/null
export NGR=160,160,96
for a in "1 a" "1 b" "2 a" "2 b"; do set -- $a; [ -f /tmp/w917/f3_$1$2.npz ] || bash /tmp/w917/oscb.sh $1 $2 x /tmp/w917/f3_$1$2.npz; done
export NGR=128,128,96
for a in "3 a"; do set -- $a; [ -f /tmp/w917/f3_$1$2.npz ] || bash /tmp/w917/oscb.sh $1 $2 x /tmp/w917/f3_$1$2.npz; done
echo OSCB3DONE $(date)

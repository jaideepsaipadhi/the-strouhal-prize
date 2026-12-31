echo 950 > /proc/self/oom_score_adj
for a in "1 a" "1 b" "2 a" "2 b" "3 a" "4 a"; do set -- $a; [ -f /tmp/w917/f2_$1$2.npz ] || bash /tmp/w917/oscb.sh $1 $2 x /tmp/w917/f2_$1$2.npz; done
export RR=0,12e3; [ -f /tmp/w917/f2_5a.npz ] || bash /tmp/w917/oscb.sh 5 a x /tmp/w917/f2_5a.npz
echo done

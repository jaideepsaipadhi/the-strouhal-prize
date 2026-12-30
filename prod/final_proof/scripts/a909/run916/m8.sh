# error of the functionals, stage by stage (mode8.py) , one mode at a time
echo 985 > /proc/self/oom_score_adj
for sp in ${L:-"2a" "2b" "1a" "1b" "3a" "4a" "5a"}; do s=${sp:0:1}; a=${sp:1:1}; [ -f /tmp/w916/mode8_$sp.npz ] || NBM=${NBM:-1} bash /tmp/w915/ct.sh $s $a mode8.py 3 1 /tmp/w916/mode8_$sp.npz > /tmp/w916/mode8_$sp.log 2>&1; done; echo M8DONE

while pgrep -f "k0e_run.py 100 300 C" >/dev/null; do sleep 5; done
for a in "1000 1000 B 1 1.39 1 0 2" "100 300 A" "30 300 A" "30 300 C" "100 100 B 2" "30 1000 B 1 1.39 1 0 2" "1000 3000 B 1 1.39 1 0 6" "100 3000 B 1 1.39 1 0 6"; do
  set -- $a; timeout 590 python k0e_run.py $1 $2 $3 ${4:-1} ${5:-1.39} ${6:-1} ${7:-1} $8 >> k0e_main.jsonl 2>>k0e_err.log
done

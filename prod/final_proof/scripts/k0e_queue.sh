for a in "30 100 B" "30 300 B" "100 300 B" "100 1000 B" "1000 1000 B" "1000 3000 B" "100 300 C" "100 300 A" "30 300 A" "30 300 C" "100 100 B 2"; do
  set -- $a; timeout 590 python k0e_run.py $1 $2 $3 ${4:-1} 1.39 1 >> k0e_main.jsonl 2>>k0e_err.log
done

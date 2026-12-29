# pA.sh "stage part need" ... : cells of condition (A), repeated until complete ; waits for memory
echo ${OOM:-900} > /proc/self/oom_score_adj
used() { ps -eo rss,args | grep -E "python3" | grep -v grep | awk '{s+=$1}END{print s/1e6}'; }
for q in "$@"; do set -- $q; for i in $(seq 40); do while awk -v u=$(used) -v n=$3 'BEGIN{exit !(u+n>5.9)}'; do sleep 10; done; mkdir -p /tmp/w916/x$1$2; CELLD=/tmp/w916/x$1$2 bash /tmp/w915/cells.sh $1 $2 0/1 /tmp/w916/A$1; grep -q ALLDONE /tmp/w916/A$1/log_$1$2.0 && break; echo "again $1 $2 $(date)"; tail -1 /tmp/w916/A$1/log_$1$2.0 | cut -c1-200; sleep 20; done; echo "stage $1$2 done $(date)"; done

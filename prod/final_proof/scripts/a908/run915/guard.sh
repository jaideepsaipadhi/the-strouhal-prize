# guard.sh LIMIT_GB cmd... : runs cmd, kills it if its resident memory exceeds the limit
L=$1; shift; "$@" & P=$!; M=0
while kill -0 $P 2>/dev/null; do R=$(ps -o rss= --ppid $P -p $P 2>/dev/null | awk '{s+=$1}END{print s/1e6}'); C=$(pgrep -P $P); for q in $C; do R=$(ps -o rss= -p $q --ppid $q | awk -v r=$R '{r+=0;if($1/1e6>r)r=$1/1e6}END{print r}'); done; M=$(awk -v a=$M -v b=$R 'BEGIN{print a>b?a:b}'); if awk -v r=$R -v l=$L 'BEGIN{exit !(r>l)}'; then echo "guard: $R GB, killed"; pkill -P $P; kill $P; break; fi; sleep .5; done; echo "peak $M GB"

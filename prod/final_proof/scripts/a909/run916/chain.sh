echo 900 > /proc/self/oom_score_adj
st() { for i in 1 2 3 4 5 6; do bash /tmp/w915/cells.sh $1 $2 0/1 $3; grep -q ALLDONE $3/log_$1$2.0 && return; echo "again $1 $2 $(date)"; sleep 60; done; }
st 1 a /tmp/w916/A1
st 1 b /tmp/w916/A1
st 2 a /tmp/w916/A2
st 2 b /tmp/w916/A2
st 3 a /tmp/w916/A3
st 4 a /tmp/w916/A4
st 5 a /tmp/w916/A5
echo CHAINDONE $(date)

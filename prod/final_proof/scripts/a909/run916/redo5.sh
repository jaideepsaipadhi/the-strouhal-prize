echo 900 > /proc/self/oom_score_adj
bash /tmp/w915/cells.sh 5 a 0/2 /tmp/w916/A5 & bash /tmp/w915/cells.sh 5 a 1/2 /tmp/w916/A5 & wait
cat > /tmp/w916/run5.sh <<'X'
D=/tmp/w916; export T2=2; rm -f $D/S5.npz; LOAD=$D/S4.npz SAVE=$D/S5.npz bash /tmp/w915/cells.sh 5 a run $D/A5
X
bash /tmp/w916/run5.sh; bash /tmp/w916/final5.sh

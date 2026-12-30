echo 960 > /proc/self/oom_score_adj; renice -n 10 $$ > /dev/null
export KIND=s KS=0 CACHE=/tmp/w917/cache
for t in 1 2 3; do WTAB=/tmp/w917/W_near.npz bash /tmp/w917/mrun.sh 5 12000:1e12 0/1 /tmp/w917/far5; grep -q ALLDONE /tmp/w917/far5/log_5.0 && break; sleep 30; done
echo "far cells done $(date)"
STAGES="3 4 5" bash /tmp/w917/srun.sh box
bash /tmp/w917/srun.sh eta
FARL=12500 bash /tmp/w917/srun.sh near
ETAX=.991 KGPX=2e-4,2e-4 XY=1.6,250 FARL=1e30 bash /tmp/w917/srun.sh xy
echo K0ALL $(date)

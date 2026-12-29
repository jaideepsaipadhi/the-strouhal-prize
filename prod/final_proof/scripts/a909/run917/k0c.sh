echo 940 > /proc/self/oom_score_adj; renice -n 2 $$ > /dev/null
STAGES=5 bash /tmp/w917/srun2.sh boxa
bash /tmp/w917/srun2.sh boxb
bash /tmp/w917/srun2.sh eta2
FARL=1e30 bash /tmp/w917/srun2.sh xy
echo K0C $(date)

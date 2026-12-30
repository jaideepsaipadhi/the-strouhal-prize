echo 940 > /proc/self/oom_score_adj; renice -n 2 $$ > /dev/null
rm -rf /tmp/w917/R_xy
FARL=12500 bash /tmp/w917/srun.sh near2
bash /tmp/w917/srun.sh boxa
bash /tmp/w917/srun.sh boxb
bash /tmp/w917/srun.sh eta2
FARL=1e30 bash /tmp/w917/srun.sh xy
echo K0B $(date)

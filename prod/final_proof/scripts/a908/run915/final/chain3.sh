# after chain2: the four solutions whose table was overwritten, then the norms (gram, rotation, final), then the independent program
while pgrep -f chain2.sh > /dev/null; do sleep 5; done
KL=1,2,3,4,5,6,7,8,9,10,11 NP_=2 TT=2 bash /tmp/w917/n/rall5.sh 31-34 /tmp/w917/n/L2b; echo "L2b done $(date)"
bash /tmp/w917/n/xruns2.sh Ga; cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908; python3 xsum17.py gram /tmp/w917/n/Ga /tmp/w917/n/rotG.npz; bash /tmp/w917/n/xruns2.sh Gb /tmp/w917/n/rotG.npz; echo "G done $(date)"
bash /tmp/w917/n/xf2.sh; echo "all done $(date)"

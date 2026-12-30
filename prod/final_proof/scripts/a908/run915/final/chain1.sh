# after K0: harmonics 1-11 of all solutions, then the error of the functionals (two stages at a time), then the norms (first pass)
while pgrep -f "rigc.py 0 0-34" > /dev/null; do sleep 5; done
echo "K0 done $(date)"; [ -f /tmp/w917/n/K0.npz ] || exit
KL=1,2,3,4,5,6,7,8,9,10,11 NP_=2 TT=2 bash /tmp/w917/n/rall2.sh 0-34 /tmp/w917/n/K1; echo "K1 done $(date)"
L="1b" NBM=1 bash /tmp/w916/m8.sh & L="3a" NBM=1 bash /tmp/w916/m8.sh & wait; echo "mode8 1b 3a done $(date)"
L="4a" NBM=1 bash /tmp/w916/m8.sh & L="5a" NBM=1 bash /tmp/w916/m8.sh & wait; echo "mode8 4a 5a done $(date)"
CERTX=/tmp/w915/yA0.npz,/tmp/w915/xF4.npz,/tmp/w915/xD3.npz,/tmp/w915/xE3.npz,/tmp/w915/yZ3c.npz T3=2 bash /tmp/w917/n/xruns.sh Fa; echo "Fa done $(date)"

# r35.sh "ILIST" : guaranteed residuals of the solutions, harmonics 1-11 (r < 2600) and 0 (whole mesh)
echo 920 > /proc/self/oom_score_adj; export CERT=/tmp/w915/xA7.npz,/tmp/w915/xF2.npz,/tmp/w915/xD2.npz,/tmp/w915/xE2.npz T=${T4:-1}; . /tmp/w915/envr.sh; export TCACHE=/tmp/w917/n/tanS;
for i in $1; do
 for K in 1,2,3 4,5,6,7 8,9,10,11; do o=/tmp/w917/n/R_${K%%,*}_$i; [ -f $o.npz ] || RMAX=2600 NB=1 NP=1 GEOC=/tmp/w915/geoR.npz nice -n 4 python3 rigc.py $K $i $o > $o.txt 2>&1; tail -1 $o.txt | cut -c1-200; done
 o=/tmp/w917/n/R_0_$i; [ -f $o.npz ] || RMAX=2.1e11 NB=1 NP=1 GEOC=/tmp/w915/geoR.npz nice -n 4 python3 rigc.py 0 $i $o > $o.txt 2>&1; tail -1 $o.txt | cut -c1-200
done; echo RDONE

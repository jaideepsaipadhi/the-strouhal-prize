# Gram matrices of the functionals, radial blocks
echo 910 > /proc/self/oom_score_adj; export CERT=/tmp/w915/xA7.npz,/tmp/w915/xF2.npz,/tmp/w915/xD2.npz,/tmp/w915/xE2.npz T=1; . /tmp/w915/envr.sh; export TCACHE=/tmp/w917/n/tanS FILES=none CHECKONLY=/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908/modes17.py; unset GEOC
a=1; for b in ${B:-3 8 16 30 60 120 250 500 1000 3000 10147}; do o=/tmp/w917/n/M_$a.npz; [ -f $o ] || RMIN=$a RMAX=$b nice -n 4 python3 rigc.py 0 0 $o > /tmp/w917/n/M_$a.txt 2>&1; tail -1 /tmp/w917/n/M_$a.txt | cut -c1-300; a=$b; done; echo MDONE

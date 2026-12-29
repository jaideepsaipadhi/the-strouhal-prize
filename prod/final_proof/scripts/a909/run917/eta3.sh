cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; D=/tmp/w917; F="$D/f3_1a.npz $D/f3_1b.npz $D/f3_2a.npz $D/f3_2b.npz $D/f3_3a.npz $D/f2_4a.npz $D/f2_5a.npz $D/f2_5b.npz"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SPL=.8 T=R:1400,T11:24700,T11y:273,a:1.1e7,da:22,db:1.43,b:5.1e5 python3 w917.py eta $D/W_eta3.npz $F > $D/eta3.log 2>&1
bash /tmp/w917/srun2.sh eta3 >> $D/k0c.log 2>&1

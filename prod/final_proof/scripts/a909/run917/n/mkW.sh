cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; D=/tmp/w917; F="$D/f3_1a.npz $D/f3_1b.npz $D/f3_2a.npz $D/f3_2b.npz $D/f3_3a.npz $D/f2_4a.npz $D/f2_5a.npz $D/f2_5b.npz"; FN="$D/f3_1a.npz $D/f3_1b.npz $D/f3_2a.npz $D/f3_2b.npz $D/f3_3a.npz $D/f2_4a.npz $D/f2_5a.npz"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -c "
import numpy as np
np.savez('/tmp/w917/MXd2.npz',M=.82*np.load('/tmp/w917/MXd.npz')['M'])"
S=0,.175,.35,.525,.7,.875,1.05,1.225,1.4,1.6,1.8,2.,2.2,2.425,2.65,2.89579632679
SPL=.7 MXF=$D/MXd2.npz T=r1:250,a1:1.4e6,b1:1e5,d1:500,A2:750,MX:4.8e7 python3 w917.py near $D/W_near2.npz $FN
SPL=.8 T=R:1400,T11:19000,T11y:210,a:8.5e6,da:17,db:1.1,b:3.9e5 python3 w917.py eta $D/W_eta2.npz $F
SPLITTH=$S SPL=.9 T=end:800,side1:5.3,nuT:2.3 python3 w917.py box $D/W_boxa.npz $F
SPLITTH=$S SPL=.9 T=f2:4.9,side2:4.3,yA2:.135,Rt:.053,T12:9. python3 w917.py box $D/W_boxb.npz $F
echo WDONE

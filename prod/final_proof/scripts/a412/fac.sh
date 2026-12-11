cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a412
E="ORTHO=0 CELL=0.816 WEMG=6.57 WQ=0.153 BETA=0.1 S=0.132 SGK=0.229 WSMOOTH=0"
# start vectors: u1 (top output of A) and A r
env $E python -c "
import os,numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('best.py').read().split(\"ck=os.environ.get('CK','/tmp/best_x.npy')\")[0])
nY=2*F.nY; G=np.load('/tmp/gkl15.npz'); a=G['al']; b=G['be']; B=np.diag(a)+np.diag(b[:-1],1); U_,s,W=np.linalg.svd(B)
u=(U_.T@G['U'][:len(a)])[0]; np.save('/tmp/fac_u0.npy',Di(u)[:nY])
acc,tot=np.load('/tmp/rv1.npy',allow_pickle=True)
try: pk=F.packY(acc)
except Exception: pk=F.packY(acc.T)
np.save('/tmp/fac_r0.npy',pk); print('init ok',flush=True)" >> /tmp/fac.log 2>&1
env $E IN=/tmp/fac_r0.npy OUT=/tmp/fac_r1.npy python ayap.py >> /tmp/fac.log 2>&1
for s in u r; do
 i0=0; [ $s = r ] && i0=1
 for j in 1 2 3; do
  k=$((i0+j-1)); n=$((k+1))
  env $E IN=/tmp/fac_${s}$k.npy OUT=/tmp/fac_l.npy python psiap.py >> /tmp/fac.log 2>&1
  env $E INLINE=1 IN=/tmp/fac_${s}$k.npy OUT=/tmp/fac_i.npy python psiap.py >> /tmp/fac.log 2>&1
  python -c "import numpy as np; np.save('/tmp/fac_d.npy',np.load('/tmp/fac_i.npy')-np.load('/tmp/fac_l.npy'))"
  env $E IN=/tmp/fac_d.npy OUT=/tmp/fac_${s}$n.npy python ayap.py >> /tmp/fac.log 2>&1
  python -c "import numpy as np; a=np.load('/tmp/fac_${s}$k.npy'); b=np.load('/tmp/fac_${s}$n.npy'); print('$s step $j |x| %.4e |Ad x| %.4e ratio %.4f'%(np.linalg.norm(a),np.linalg.norm(b),np.linalg.norm(b)/np.linalg.norm(a)),flush=True)" >> /tmp/fac.log
 done
done

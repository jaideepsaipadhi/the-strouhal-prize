cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a412
E="ORTHO=0 CELL=0.816 WEMG=6.57 WQ=0.153 BETA=0.1 S=0.132 SGK=0.229 WSMOOTH=0"
env $E python -c "
import os,numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('best.py').read().split(\"ck=os.environ.get('CK','/tmp/best_x.npy')\")[0])
nY=2*F.nY; G=np.load('/tmp/gkl15.npz'); a=G['al']; b=G['be']; B=np.diag(a)+np.diag(b[:-1],1); U_,s,W=np.linalg.svd(B)
UU=U_.T@G['U'][:len(a)]
for i in (1,2,3): np.save('/tmp/facq%d.npy'%(i+1),Di(UU[i])[:nY])
print('init ok',flush=True)" >> /tmp/facu.log 2>&1
for i in 2 3 4; do
  env $E IN=/tmp/facq$i.npy OUT=/tmp/fac_l.npy python psiap.py >> /tmp/facu.log 2>&1
  env $E INLINE=1 IN=/tmp/facq$i.npy OUT=/tmp/fac_i.npy python psiap.py >> /tmp/facu.log 2>&1
  python -c "import numpy as np; np.save('/tmp/fac_d.npy',np.load('/tmp/fac_i.npy')-np.load('/tmp/fac_l.npy'))"
  env $E IN=/tmp/fac_d.npy OUT=/tmp/facq${i}o.npy python ayap.py >> /tmp/facu.log 2>&1
  python -c "import numpy as np; a=np.load('/tmp/facq$i.npy'); b=np.load('/tmp/facq${i}o.npy'); print('u$i ratio %.4f'%(np.linalg.norm(b)/np.linalg.norm(a)),flush=True)" >> /tmp/facu.log
done

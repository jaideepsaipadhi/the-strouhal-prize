# apply A_Y = [(I-M)^-1]_YY (Schur inverse, exact complement) to raw Y vector IN -> OUT (raw)
import os, numpy as np
exec(open('best.py').read().split("ck=os.environ.get('CK','/tmp/best_x.npy')")[0])
nY=2*F.nY; h=np.load(os.environ['IN']); x=Dm(K_.Q(Di(np.r_[Dm(np.r_[h,np.zeros(K_.n-nY)])[:nY],np.zeros(K_.n-nY)])))
y=neu(M,x,tol=4e-3); y[nY:]=0; np.save(os.environ['OUT'],Di(y)[:nY]); print('ay done')

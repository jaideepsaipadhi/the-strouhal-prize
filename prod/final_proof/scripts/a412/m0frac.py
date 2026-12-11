import os,numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('best.py').read().split("ck=os.environ.get('CK','/tmp/best_x.npy')")[0])
import cplstep as CP
nY=2*F.nY
for i in range(1,8):
  v=np.load('/tmp/v%draw.npy'%i); Y=F.unpackY(np.real(v[:nY])) if not np.iscomplexobj(v) else F.unpackY(np.real(v[:nY]))
  en=np.array([np.linalg.norm(Y[:,m]) for m in range(Y.shape[1])]); en2=en**2/ (en**2).sum()
  P0,P1,w=CP.profiles(Y); G=2*np.pi*float((np.real(w[:,0])*CP.wr).sum())
  print('v%d  m0 frac %.3f  m1 %.3f  m2 %.3f  Gamma(R) %.3e  |Y| %.3e'%(i,en2[0],en2[1],en2[2] if len(en2)>2 else 0,G,np.sqrt((en**2).sum())),flush=True)

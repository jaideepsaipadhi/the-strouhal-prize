import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
import nkmf as K
h=K.Rp(np.load('/tmp/v1raw.npy')); h[2*F.nY:]=0; h/=np.linalg.norm(Dm(h)[:2*F.nY])
y=F.Emv(h); A=np.array(F.MISM); last=A[A[:,1]==A[:,1].max()]
d=last[:,2]-last[:,3]; print('steps',len(last),'|u_disc-u_1D| rms %.3e  |u_1D| rms %.3e  |u_disc| rms %.3e  rel %.3e'%(np.sqrt((d**2).mean()),np.sqrt((last[:,3]**2).mean()),np.sqrt((last[:,2]**2).mean()),np.sqrt((d**2).mean()/(last[:,3]**2).mean())))

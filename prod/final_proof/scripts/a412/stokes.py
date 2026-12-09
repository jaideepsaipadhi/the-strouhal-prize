import numpy as np, os
exec(open('kelchk.py').read().split("os.environ['INLINE']")[0])
import cplstep as CP
e=[]
for n in range(0,len(Ys),8):
  P0,P1,w=CP.profiles(Ys[n]); G=2*np.pi*float((np.real(w[:,0])*CP.wr).sum()); uT=ut0(Ys[n])[-1]; e.append((G/(2*np.pi*48.0),uT))
e=np.array(e); print('static Stokes check: rel err %.3e'%(np.linalg.norm(e[:,0]-e[:,1])/np.linalg.norm(e[:,1])))

import numpy as np
np.set_printoptions(precision=3,linewidth=220)
q=np.load('/tmp/w915/dumpA.npz');T=q['T0'][:,:,0];U=q['U0'][:,:,0];R=q['Rl'];print(q['unit'],T.shape,U.shape,'yU',q['yU'])
for i in (0,1,5,34): print('solution',i,' '.join('%.0e:%.2e'%(r,abs(T[int(np.argmin(abs(R-r))),:,i]).max()) for r in (10,100,1e3,3e3,1e4,3e4,1e5,3e5,1e6,3e6,1e7,3e7,1e8,3e8,1e9,2e9,3e9,4e9,6e9,1e10,2e10,4e10,8e10,1.2e11,1.6e11)))
for j in range(U.shape[2]): print('unit',q['unit'][j],' '.join('%.0e:%.2e'%(r,abs(U[int(np.argmin(abs(R-r))),:,j]).max()) for r in (10,1e3,1e5,1e6,1e7,1e8,1e9,2e9,3e9,4e9,6e9,1e10,2e10,4e10,8e10,1.2e11,1.6e11)))

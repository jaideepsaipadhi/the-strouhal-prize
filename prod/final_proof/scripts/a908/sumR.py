"""915: R of condition (C) from the outputs of rigc.py.   usage: sumR.py K0.npz K1.npz ANN
   K0: steady harmonic, r < R_e ; K1: harmonics 1-11 and the products above 11 ; ANN: bound for the coefficient 1 of T_0 on the annulus beyond R_e ; env CERT = files with the coefficients par"""
import sys,os,numpy as np
a,b=np.load(sys.argv[1]),np.load(sys.argv[2]);assert list(a['i'])==list(range(35)) and list(b['i'])==list(range(35));assert not a['b'][:,1:].any() and not b['b'][:,0].any() and b['b'][:,1:12].min()>0 and b['b'][:,12:].min()>=0 and a['b'][:,0].min()>0
be=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../a909/beta916.npz'))['beta'][:35];w=np.sqrt(be);B=a['b']+b['b'];A=B*w[:,None];Ri=(A**2).sum(1)**.5
P=sum(f['par'][:35,0] for f in map(np.load,os.environ['CERT'].split(',')) if 'par' in f.files);pa=float((be*P**2).sum()**.5);ann=float(sys.argv[3])*pa
print('weighted bound of each solution: '+' '.join('%d:%.3f'%(i,v) for i,v in enumerate(Ri)));print('by harmonic: '+' '.join('%d:%.1e'%(k,(A[:,k]**2).sum()**.5) for k in range(A.shape[1]) if A[:,k].any()))
R=float((Ri**2).sum()**.5);print('r < R_e: %.4f ; (sum beta_i a_i^2)^(1/2) = %.3f , annulus beyond R_e: %.4f ; R <= %.4f'%(R,pa,ann,(R+ann)*(1+1e-9)))

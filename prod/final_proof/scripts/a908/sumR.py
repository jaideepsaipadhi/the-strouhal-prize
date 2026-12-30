"""915: R of condition (C) from the outputs of rigc.py.   usage: sumR.py K0.npz K1.npz[,K2.npz,...] ANN [K12.npz]
   K0: steady harmonic, r < R_e ; K1, K2, ..: harmonics 1-11 and the products above 11 (every solution in exactly one file) ; ANN: bound for the coefficient 1 of T_0 on the annulus beyond R_e ; env CERT = files with the coefficients par
   K12 (919): the harmonics 12-17 for r < 200.  In K1, K2, .. these harmonics contain only the part r > R_k.  Both bounds are added."""
import sys,os,numpy as np
a=np.load(sys.argv[1]);assert list(a['i'])==list(range(35));B=a['b'].copy();assert not B[:,1:].any() and B[:,0].min()>0;seen=[]
for f in sys.argv[2].split(','):
    z=np.load(f)
    for i,b in zip(z['i'],z['b']): assert int(i) not in seen and b[0]==0 and b[1:12].min()>0 and b[12:].min()>=0;seen.append(int(i));B[int(i)]+=b
assert sorted(seen)==list(range(35))
if len(sys.argv)>4: z=np.load(sys.argv[4]);assert list(z['i'])==list(range(35)) and z['b'][:,12:18].min()>0;B[:,12:18]+=z['b'][:,12:18]
be=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../a909/beta916.npz'))['beta'][:35];A=B*np.sqrt(be)[:,None];Ri=(A**2).sum(1)**.5
P=sum(f['par'][:35,0] for f in map(np.load,os.environ['CERT'].split(',')) if 'par' in f.files);pa=float((be*P**2).sum()**.5);ann=float(sys.argv[3])*pa
print('weighted bound of each solution: '+' '.join('%d:%.4f'%(i,v) for i,v in enumerate(Ri)));print('by harmonic: '+' '.join('%d:%.1e'%(k,(A[:,k]**2).sum()**.5) for k in range(A.shape[1]) if A[:,k].any()))
R=float((Ri**2).sum()**.5);print('harmonics 1 and higher: %.4f ; r < R_e: %.4f ; (sum beta_i a_i^2)^(1/2) = %.3f , annulus beyond R_e: %.4f ; R <= %.4f'%(float((A[:,1:]**2).sum()**.5),R,pa,ann,(R+ann)*(1+1e-9)))

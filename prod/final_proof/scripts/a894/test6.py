from space import *
S=Space(3)
for nm in ('H1','S'):
    G=S.gram(nm);t=time.time();R=RGram(S,S.gram()+G if nm=='S' else G);rng=np.random.default_rng(0);z=rng.standard_normal(S.N)+1j*rng.standard_normal(S.N);z[S.sl(0)]=z[S.sl(0)].real
    a=R.app(z);G=S.gram()+G if nm=='S' else G;b=S.gapply(G,z);print(nm,'%.0fs'%(time.time()-t),'app vs gapply %.1e'%(np.linalg.norm(a-b)/np.linalg.norm(b)),'solve err (coef) %.1e'%(np.linalg.norm(R.solve(a)-z)/np.linalg.norm(z)),'(resid) %.1e'%(np.linalg.norm(R.app(R.solve(z))-z)/np.linalg.norm(z)),'nnz',R.A[1].nnz,[R.lu[s][1].nnz for s in (0,1,2)])
    t=time.time();R.solve(z);print('solve %.2fs'%(time.time()-t))

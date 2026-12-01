import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
ip,ph=g['ip'],g['ph']
d=np.load('/tmp/blk_VW.npy',allow_pickle=True).item(); V=d['V']; W=d['W']; k=len(W)
H=np.array([[ip(V[i],W[j]) for j in range(k)] for i in range(len(V))])
G=np.array([[ip(V[i],V[j]) for j in range(len(V))] for i in range(len(V))])
print('k=%d, |V^*V - I| = %.1e'%(k,np.abs(G-np.eye(len(V))).max()))
H11=H[:k,:k]; H21=H[k:,:k]
# true residual of Arnoldi: W - V H (G-norm), columnwise
R=[W[j]-sum(H[i,j]*V[i] for i in range(len(V))) for j in range(k)]
print('max Arnoldi defect %.1e'%max(np.sqrt(abs(ip(r,r))) for r in R))
s11=np.linalg.svd(np.eye(k)-H11,compute_uv=False); print('sigma_min(I-H11)=%.4f (1/s=%.2f)'%(s11[-1],1/s11[-1]))
print('||H21|| (leak V->complement) = %.4f'%np.linalg.norm(H21,2))

# 609: power run of the deflated map P_perp Psi P_perp (slow pair removed, phase removed), G norm
import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
  sys.argv=['arn_psi.py','0']; a=runpy.run_path('arn_psi.py')
ip,ph=g['ip'],g['ph']; Y=np.load('/tmp/psipow_Y.npy'); K=len(Y)
G=np.array([[ip(p,q) for q in Y] for p in Y]); L=np.linalg.cholesky(G).T; Linv=np.linalg.inv(L)
X,Xp=L[:,:-1],L[:,1:]; U,s,Vt=np.linalg.svd(X,full_matrices=False); r=4; U,s,Vt=U[:,:r],s[:r],Vt[:r]
A=U.T@Xp@Vt.T/s; ev,W=np.linalg.eig(A); j=np.argmax(abs(ev)); w=U@W[:,j]   # whitened coords
Q=np.einsum('i,i...->...',Linv@w,Y) if False else None
c=Linv@w; v=sum(c[i]*Y[i] for i in range(K))   # complex combination of real-packed states? Y entries are complex field coeffs
# real 2D subspace: states are complex coefficient arrays of a real field; Psi is real-linear on the packed (re,im) vector.
pack=lambda y: np.r_[y.real.ravel(),y.imag.ravel()]; unpack=g['un']
Yr=np.array([pack(y) for y in Y]); vr=(c[:,None]*Yr).sum(0)  # complex vector in packed real space
B=[unpack(vr.real),unpack(vr.imag),ph]
# G-orthonormalize basis (phase + pair)
Qb=[]
for b in B:
  for q in Qb: b=b-ip(q,b)*q
  Qb.append(b/np.sqrt(ip(b,b)))
def Pp(y):
  for q in Qb: y=y-ip(q,y)*q
  return y
print('pair mu', ev[j], flush=True)
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 5)
y=Y[0]*0; nb,NM=y.shape
y=(rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM)))*np.exp(-np.arange(NM)/12.)[None,:]
y=Pp(y); n0=np.sqrt(ip(y,y))
for k in range(1,5):
  y=Pp(a['apply'](y)); print('k=%d ||(PPsiP)^k x||/||x|| = %.3f'%(k,np.sqrt(ip(y,y))/n0),flush=True)

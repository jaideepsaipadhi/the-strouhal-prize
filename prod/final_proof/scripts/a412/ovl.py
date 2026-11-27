import numpy as np
def L(f):
  h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
  d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND))//8; ri=np.array(d[o:o+nq]); o+=nq
  B0=np.array(d[o:o+nq*nb]).reshape(nq,nb); o+=nq*nb; B1=np.array(d[o:o+nq*nb]).reshape(nq,nb); o+=3*nq*nb+nb*nq+NM
  S=nb*nb; Gm=[]
  for m in range(NM): Gm.append(2*np.pi*(1 if m==0 else 2)*np.array(d[o:o+S]).reshape(nb,nb)); o+=2*S
  return dict(nb=nb,nq=nq,NM=NM,M=M,rq=1/ri,B0=B0,B1=B1,Gm=Gm)
A36,A48,AK=L('/tmp/c36.bin'),L('/tmp/c48.bin'),L('/tmp/arnv.bin')
def state(f,P): w=np.fromfile(f).reshape(P['M'],2,P['nb']*P['NM'])[-1]; return (w[0]+1j*w[1]).reshape(P['nb'],P['NM'])
y36=state('/tmp/c36W.bin',A36); y48=state('/tmp/c48W.bin',A48)
# psi_36 on c48 quad radii: r<=36 direct (same element quadrature), r>36 harmonic continuation
rq=A48['rq']; ps=np.zeros((A48['nq'],A36['NM']),complex)
from scipy.interpolate import interp1d
p36=A36['B0']@y36; o=np.argsort(A36['rq']); f=interp1d(A36['rq'][o],p36[o],axis=0,bounds_error=False,fill_value='extrapolate')
inside=rq<=36; ps[inside]=f(rq[inside]); edge=f(36.0); m_=np.arange(A36['NM'])
ps[~inside]=edge[None,:]*(36.0/rq[~inside,None])**m_[None,:]; ps[~inside,0]=edge[0]
# LSQ into c48 basis per m (psi values), weights r dr ~ 1
B0=A48['B0']; c=np.linalg.lstsq(B0,ps,rcond=None)[0]   # (nb, NM36)
r_=y48[:, :A36['NM']]-c
NMk=AK['NM']; r_=r_[:,:NMk]; ny=AK['nb']*NMk
def G(x):
  X=x.reshape(AK['nb'],NMk); return np.stack([AK['Gm'][m]@X[:,m] for m in range(NMk)],1)
gn=lambda x: np.sqrt(np.real(np.vdot(x.ravel(),G(x).ravel())))
print('|residual proxy| %.3e  |y48| %.3e  ratio %.2e'%(gn(r_),gn(y48[:,:NMk]),gn(r_)/gn(y48[:,:NMk])))
A=np.load('/tmp/arnv.npz'); H=A['H']; V=A['V']; k=H.shape[1]
def Gv(v):
  X=v[:ny].reshape(AK['nb'],NMk)+1j*v[ny:].reshape(AK['nb'],NMk); return G(X)
Gk=np.array([[np.real(np.vdot((V[i][:ny]+1j*V[i][ny:]).reshape(AK['nb'],NMk).ravel(),Gv(V[j]).ravel())) for j in range(k+1)] for i in range(k+1)])
R=np.linalg.cholesky((Gk+Gk.T)/2).T; C=(R@H@np.linalg.inv(R[:k,:k]))[:k,:k]
ev,Wr=np.linalg.eig(C); evl,Wl=np.linalg.eig(C.T.conj()); o=np.argsort(-abs(ev)); ja=o[1]
ra=Wr[:,ja]; la=Wl[:,np.argmin(abs(evl.conj()-ev[ja]))]; print('mu_a',np.round(ev[ja],3))
Q=np.linalg.inv(R)   # V^T R^-1 columns G-orthonormal
def coef(X):
  x=np.r_[X.real.ravel(),X.imag.ravel()]; GX=G(X); gx=np.r_[GX.real.ravel(),GX.imag.ravel()]
  return Q.T@(V@gx)
for name,X in (('residual proxy',r_),('generic smooth (y48 itself)',y48[:,:NMk]),('Krylov start V0',(V[0][:ny]+1j*V[0][ny:]).reshape(AK['nb'],NMk))):
  cc=coef(X); al=(la.conj()@cc[:k])/(la.conj()@ra)*np.linalg.norm(ra)
  print('%-28s |amplitude coef|/|field| = %.2e'%(name,abs(al)/gn(X)))

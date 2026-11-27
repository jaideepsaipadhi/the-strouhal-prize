import numpy as np
f='/tmp/arnv.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
assert (np.load('/tmp/arnv.bin.perm.npy')==np.load('/tmp/y048M.bin.perm.npy')).all()
d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND+nq+4*nq*nb+nb*nq))//8+NM; S=nb*nb; Gm=[]
for m in range(NM): Gm.append(2*np.pi*(1 if m==0 else 2)*np.array(d[o:o+S]).reshape(nb,nb)); o+=2*S
ny=nb*NM
def G(x):
  out=np.zeros_like(x)
  for p in (0,ny):
    X=x[p:p+ny].reshape(nb,NM); out[p:p+ny]=np.stack([Gm[m]@X[:,m] for m in range(NM)],1).ravel()
  return out
A=np.load('/tmp/arnv.npz');H=A['H'];V=A['V'];k=H.shape[1]
Gk=V@np.array([G(v) for v in V]).T;Gk=(Gk+Gk.T)/2;R=np.linalg.cholesky(Gk).T;Ri=np.linalg.inv(R)
C=(R@H@np.linalg.inv(R[:k,:k]))[:k,:k];ev,Wr=np.linalg.eig(C);evl,Wl=np.linalg.eig(C.T.conj());o_=np.argsort(-abs(ev))
ja=o_[1]; ra=Wr[:,ja]; la=Wl[:,np.argmin(abs(evl.conj()-ev[ja]))]; print('mu_a',ev[ja])
# response, truncate to m<=96
ny2=nb*257; W=np.fromfile('/tmp/y048MW.bin').reshape(5,2,ny2)[-1]
x=np.r_[W[0].reshape(nb,257)[:,:NM].ravel(),W[1].reshape(nb,257)[:,:NM].ravel()]; x[ny:].reshape(nb,NM)[:,0]=0
Gx=G(x); nx=np.sqrt(x@Gx); Q=(V[:k+1].T@Ri)  # columns G-orthonormal
c=Q.T@Gx; print('|x| m<=96 %.3e, in Krylov span %.3e'%(nx,np.linalg.norm(c)))
alpha=(la.conj()@c[:k])/(la.conj()@ra)*np.linalg.norm(ra); print('amplitude coef |alpha| (unit r_a) %.3e'%abs(alpha))

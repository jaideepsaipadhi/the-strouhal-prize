import numpy as np,sys
f,npz=sys.argv[1],sys.argv[2]
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=(10*8+8*(3+M+3*M*M+ND+nq+4*nq*nb+nb*nq))//8+NM; S=nb*nb; Gm=[]
for m in range(NM): Gm.append(2*np.pi*(1 if m==0 else 2)*np.array(d[o:o+S]).reshape(nb,nb)); o+=2*S
A=np.load(npz);H=A['H'];V=A['V'];k=H.shape[1];ny=nb*NM
def G(x):
  out=np.zeros_like(x)
  for p in (0,ny):
    X=x[p:p+ny].reshape(nb,NM); out[p:p+ny]=np.stack([Gm[m]@X[:,m] for m in range(NM)],1).ravel()
  return out
Gk=V@np.array([G(v) for v in V]).T; Gk=(Gk+Gk.T)/2
R=np.linalg.cholesky(Gk).T; C=(R@H@np.linalg.inv(R[:k,:k]))[:k,:k]
ev,Wr=np.linalg.eig(C); evl,Wl=np.linalg.eig(C.T.conj())
o=np.argsort(-abs(ev))
for j in o[:6]:
  l=Wl[:,np.argmin(abs(evl.conj()-ev[j]))]; r=Wr[:,j]
  print(np.round(ev[j],4),'kappa %.2f'%(np.linalg.norm(l)*np.linalg.norm(r)/abs(l.conj()@r)))
rp=Wr[:,o[0]]; ra=Wr[:,o[1]]; la=Wl[:,np.argmin(abs(evl.conj()-ev[o[1]]))]
ap=ra-(rp.conj()@ra)/(rp.conj()@rp)*rp
print('kappa_eff (phase projected out) %.2f'%(np.linalg.norm(la)*np.linalg.norm(ap)/abs(la.conj()@ap)), 'angle(rp,ra) cos %.3f'%(abs(rp.conj()@ra)/np.linalg.norm(rp)/np.linalg.norm(ra)))

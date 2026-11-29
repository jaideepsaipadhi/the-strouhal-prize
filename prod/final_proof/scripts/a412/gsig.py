import numpy as np,sys
A=np.load(sys.argv[1]); V=A['V']; Hm=A['H']; k=Hm.shape[1]
f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1; ny=nb*NM
d=np.memmap(f,np.float64,'r'); o=10+3+M+3*M*M+ND+nq+5*nq*nb+NM
Ms=[np.array(d[o+2*m*nb*nb:o+(2*m+1)*nb*nb]).reshape(nb,nb) for m in range(NM)]
un=lambda x:(x[:ny]+1j*x[ny:]).reshape(nb,NM)
ip=lambda a,b: sum((1 if m==0 else 2)*np.conj(a[:,m])@Ms[m]@b[:,m] for m in range(NM)).real
Y=[un(v) for v in V[:k+1]]; G=np.array([[ip(a,b) for b in Y] for a in Y])
ph=np.load('/tmp/phallSF.npy')[0][:,:NM]; p=np.array([ip(a,ph) for a in Y])
R=np.linalg.cholesky(G).T            # G = R^T R ; x=V c -> ||x||_G=|R c|
Hb=np.eye(k+1)[:,:k]-Hm
# restrict input to G-complement of phase: c with p[:k]^T c' where x=V_k c ... phase coefficient vector in Krylov coords
Rk=R[:k,:k]; q=np.linalg.solve(Rk.T,p[:k]); q/=np.linalg.norm(q)   # phase direction in whitened input coords (projection onto span)
P=np.eye(k)-np.outer(q,q)
Mw=R@Hb@np.linalg.inv(Rk)
s_all=np.linalg.svd(Mw,compute_uv=False)
U,s,Wt=np.linalg.svd(Mw@P); s=s[:k-1]
phres=np.linalg.norm(p[:k]@np.linalg.solve(G[:k,:k],p[:k]))/ip(ph,ph)
print('k',k,' phase captured by Krylov span (G):',round(np.sqrt(phres),4))
print('G-norm sigma all:',np.round(s_all,4)); print('G-norm sigma, phase projected:',np.round(s,4),' 1/smin=%.2f'%(1/s[-1]))
x=V[:k].T@(np.linalg.inv(Rk)@(P@Wt[k-2])); y=un(x)
rq=1/np.array(d[10+3+M+3*M*M+ND:10+3+M+3*M*M+ND+nq]); oq=10+3+M+3*M*M+ND+nq
B0=np.array(d[oq:oq+nq*nb]).reshape(nq,nb); B1=np.array(d[oq+nq*nb:oq+2*nq*nb]).reshape(nq,nb)
oo=np.argsort(rq); wq=np.zeros(nq); wq[oo]=np.gradient(rq[oo])*rq[oo]; mv=np.arange(NM); cm=np.where(mv==0,1,2)
e=(abs(1j*mv*(B0@y)/rq[:,None])**2+abs(B1@y)**2)*wq[:,None]*cm; em=e.sum(0)
print('smin vec r-share',[round(e[(rq>=a)&(rq<b)].sum()/e.sum(),2) for a,b in ((1,3),(3,10),(10,30),(30,44),(44,48.1))],'m-share',np.round(em[:6]/em.sum(),2))
ev,Wr=np.linalg.eig(Hm[:k,:k]); 
for j in np.argsort(abs(ev-1))[:3]:
  z=V[:k].T@Wr[:,j]; zz=un(z); print(' ritz %.3f%+.3fi  G-cos with smin vec %.2f'%(ev[j].real,ev[j].imag,abs(ip(zz,y)+0j)/np.sqrt(ip(zz,zz)*ip(y,y)) if False else 0) )

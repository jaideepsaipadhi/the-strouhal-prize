# 792b: z2phase2 results in the NK norm of 750 (enstrophy+0.1E Cholesky on Y; z0 x0.25, F x0.05, GK x2.6e-4).
# Split-norm phase term = |w.D2 / w.v| * ||v||_D ; bulk = ||D2||_D (D2 lives in Y only).
import numpy as np, sys
sys.argv=['x']; import floqc as F
exec(open('nkwpow.py').read().split("if os.environ.get('COMP')")[0].split("K_=")[0]) if False else None
f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); nb,NM=h[0],h[2]+1; dm=np.memmap(f,np.float64,'r'); M_,ND,nq=h[5],h[8],h[1]
cv=open('/tmp/cv48Ud1.bin','rb'); PIV=np.fromfile(cv,np.int64,NM); SV=np.fromfile(cv,np.float64,NM*nb).reshape(NM,nb)
o_=10+3+M_+3*M_*M_+ND; ri=np.array(dm[o_:o_+nq]); o_+=nq; Bd=[np.array(dm[o_+k*nq*nb:o_+(k+1)*nq*nb]).reshape(nq,nb) for k in range(4)]; wq=np.load('/tmp/quadw.npy')
oE=10+3+M_+3*M_*M_+ND+nq+4*nq*nb+nb*nq+NM; Lt=[]
for m in range(NM):
  Om=-(Bd[2]+ri[:,None]*Bd[1]-(m*m)*(ri**2)[:,None]*Bd[0]); G=(1.0 if m==0 else 2.0)*(Om.T@(wq[:,None]*Om)+0.1*np.array(dm[oE+2*m*nb*nb:oE+2*m*nb*nb+nb*nb]).reshape(nb,nb)); G=0.5*(G+G.T)
  p=PIV[m]; idx=np.r_[0:p,p+1:nb]; Pm=np.zeros((nb,nb-1)); Pm[idx,np.arange(nb-1)]=1; Pm[p,:]=SV[m][idx]
  Gr=Pm.T@G@Pm; Gr+=1e-12*np.trace(Gr)/len(Gr)*np.eye(len(Gr)); Lt.append((np.linalg.cholesky(Gr).T,G))
def nY(Y):   # NK norm of a filled Y (nb,NM): sqrt(sum_m y^H G y)
  return np.sqrt(sum(np.real(np.vdot(Y[:,m],Lt[m][1]@Y[:,m])) for m in range(NM)))
o=2*F.nY; sl={}; oo=o
for k,sh,cx in F.KEYS:
  mlen=int(np.prod(sh))*(2 if cx else 1); sl[k]=slice(oo,oo+mlen); oo+=mlen
wts=dict(z0=0.25,emg=1.0,GK=2.6e-4,F=0.05,Qtab=1.0)
def nX(x): return np.sqrt(nY(F.unpackY(x[:o]))**2+sum((wts[k]*np.linalg.norm(x[s]))**2 for k,s in sl.items()))
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); j=np.argmin(abs(mu-0.9574)); v=np.real(V[:,j])
muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy'); w=np.real(W[:,np.argmin(abs(muT-0.9574))]); wv=w@v; nv=nX(v)
S=np.load('/tmp/z2save.npy',allow_pickle=True); best_p=best_b=0
for name,acc,tot in S:
  nb_=nY(acc)
  if nb_<1e-12: continue
  ph=abs(tot/wv)*nv; best_p=max(best_p,ph); best_b=max(best_b,nb_)
  print('%-24s bulk %.3e  phase %.3e  ratio %.2f'%(name,nb_,ph,ph/nb_))
print('SUP ratio (max phase / max bulk) in NK norm: %.2f   (||v||_D %.3e)'%(best_p/best_b,nv))

# 750: worst-case ||D (QE)^2 D^-1|| with F block weighted by s (power iteration on M^T M).
import numpy as np, os, time
import nkmf as K_
F=K_.F; F.DC.tables(F.NT,F.NT)
o=2*F.nY; sl={}
for k,sh,cx in F.KEYS:
  m=int(np.prod(sh))*(2 if cx else 1); sl[k]=slice(o,o+m); o+=m
KK=int(os.environ.get('KK','2')); s=float(os.environ.get('S','0.05')); d=np.ones(K_.n); d[sl['F']]=s; d[sl['GK']]=float(os.environ.get('SGK','1'))
d[sl['emg']]=float(os.environ.get('WEMG','1')); d[sl['Qtab']]=float(os.environ.get('WQ','1'))
# 750b: Y block in vorticity L^2 (per-m Cholesky of P^T G_W P, as mT.py NORM=W); z0 in grid vorticity L^2 (sqrt cell area)
if os.environ.get('WY','1')=='1':
  f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); nb,NM=h[0],h[2]+1; dm=np.memmap(f,np.float64,'r'); M_,ND,nq=h[5],h[8],h[1]
  cv=open('/tmp/cv48Ud1.bin','rb'); PIV=np.fromfile(cv,np.int64,NM); SV=np.fromfile(cv,np.float64,NM*nb).reshape(NM,nb)
  o_=10+3+M_+3*M_*M_+ND; ri=np.array(dm[o_:o_+nq]); o_+=nq; Bd=[np.array(dm[o_+k*nq*nb:o_+(k+1)*nq*nb]).reshape(nq,nb) for k in range(4)]; wq=np.load('/tmp/quadw.npy')
  Lt=[]; Lti=[]; beta=float(os.environ.get('BETA','0')); oE=10+3+M_+3*M_*M_+ND+nq+4*nq*nb+nb*nq+NM
  for m in range(NM):
    Om=-(Bd[2]+ri[:,None]*Bd[1]-(m*m)*(ri**2)[:,None]*Bd[0]); _a=float(os.environ.get('ALPHA','0')); _wr=np.exp(2*_a*(1.0/ri-1.0)) if _a!=0 else 1.0; G=(1.0 if m==0 else 2.0)*(Om.T@((wq*_wr)[:,None]*Om)); G=G+(1.0 if m==0 else 2.0)*beta*np.array(dm[oE+2*m*nb*nb:oE+2*m*nb*nb+nb*nb]).reshape(nb,nb); G=0.5*(G+G.T)
    p=PIV[m]; idx=np.r_[0:p,p+1:nb]; Pm=np.zeros((nb,nb-1)); Pm[idx,np.arange(nb-1)]=1; Pm[p,:]=SV[m][idx]
    Gr=Pm.T@G@Pm; Gr+=1e-12*np.trace(Gr)/len(Gr)*np.eye(len(Gr)); C_=np.linalg.cholesky(Gr); Lt.append(C_.T); Lti.append(np.linalg.inv(C_.T))
  nm=NM*(nb-1)
  def appY(v,T,tr=False):
    o=v.copy()
    for part in (0,nm):
      Z=v[part:part+nm].reshape(NM,nb-1); o[part:part+nm]=np.stack([(T[m].T if tr else T[m])@Z[m] for m in range(NM)]).ravel()
    return o
  cell=float(os.environ['CELL']) if 'CELL' in os.environ else np.sqrt(abs(np.diff(np.asarray(F.S.x)).mean()*np.diff(np.asarray(F.S.y)).mean()))
  d[0:2*F.nY]=1; d[slice(2*F.nY,2*F.nY+F.N)]=cell*(np.exp(-float(os.environ.get('ZALPHA','0'))*(np.asarray(F.S.x)[:,None]-36.0)*np.ones(F.SH)).ravel()); print('cell',cell,flush=True)
  def Dm(x): return appY(d*x,Lt)
  def Di(x): return appY(x,Lti)/d
  def DmT(x): return d*appY(x,Lt,True)
  def DiT(x): return appY(x/d,Lti,True)
  M=lambda x: Dm(K_.EQn(Di(x),KK)); MT=lambda y: DiT(K_.EQnT(DmT(y),KK))
else:
  M=lambda x: d*K_.EQn(x/d,2); MT=lambda y: K_.EQnT(y/d,2)/d
if os.environ.get('COMP')=='1':   # 751: complement of the m=0 edge channel
  msk=np.ones(K_.n); msk[0:344]=0; msk[F.nY:F.nY+344]=0; msk[sl['F']]=0; msk[sl['GK']]=0
  M0_,MT0_=M,MT; M=lambda x: msk*M0_(msk*x); MT=lambda y: msk*MT0_(msk*y)
x=K_.Rp(np.random.default_rng(3).standard_normal(K_.n)); x=x*(msk if os.environ.get('COMP')=='1' else 1); x/=np.linalg.norm(x); t0=time.time()
bk=lambda v:' '.join('%s=%.1e'%(k,np.linalg.norm(v[q])) for k,q in [('Y',slice(0,2*F.nY))]+list(sl.items()))
for it in range(int(os.environ.get('IT','7'))):
  y=M(x); g=np.linalg.norm(y); x=MT(y); x/=np.linalg.norm(x)
  bk=lambda v:' '.join('%s=%.1e'%(k,np.linalg.norm(v[q])) for k,q in [('Y',slice(0,2*F.nY))]+list(sl.items()))
  print('  out',bk(y),' in',bk(x),flush=True); np.save('/tmp/nkw_x.npy',x)
  print('it %d  ||Mx||=%.4e  ymax-block F=%.2e Y=%.2e  (%.0fs)'%(it,g,np.linalg.norm(y[sl['F']]),np.linalg.norm(y[:2*F.nY]),time.time()-t0),flush=True)

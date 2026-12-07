# 790: phase content of the orbit residual: w_E . r = sum_n Re< lambda_{n+1}, H M^-1 b_n >,
# lambda = per-step adjoint disc bars of one E-adjoint period seeded with E's left phase vector, b_n = <R(t_n+H/2), phi> (windows r<5, r>40)
import numpy as np, sys, os
sys.argv=['x']; import floqc as F
A=F.A; NM=F.NM; nb=F.nb; PIV=F.PIV; H=F.M.H; NST=F.NST
f='/tmp/c48U.bin'; h=np.fromfile(f,np.int64,10); nq=h[1]; M_,ND=h[5],h[8]; d=np.memmap(f,np.float64,'r')
o_=10+3+M_+3*M_*M_+ND; ri=np.array(d[o_:o_+nq]); o_+=nq; Bd=[np.array(d[o_+k*nq*nb:o_+(k+1)*nq*nb]).reshape(nq,nb) for k in range(3)]; oE=o_+4*nq*nb+nb*nq+NM
wq=np.load('/tmp/quadw.npy'); SV=np.fromfile(open('/tmp/cv48Ud1.bin','rb'),np.float64,NM+NM*nb)[NM:].reshape(NM,nb)
# energy Gram normalisation check: Ms vs quadrature Gram
mms=[]; Mred=[]; Pms=[]
for m in range(NM):
  Ms=np.array(d[oE+2*m*nb*nb:oE+2*m*nb*nb+nb*nb]).reshape(nb,nb); Ms=0.5*(Ms+Ms.T)
  Gq=Bd[1].T@(wq[:,None]*Bd[1])+(m*m)*Bd[0].T@((wq*ri**2)[:,None]*Bd[0])
  if m in (0,1,5): mms.append('m%d Ms/Gq %.4f'%(m,np.trace(Ms)/np.trace(Gq)))
  p=PIV[m]; ix=np.r_[0:p,p+1:nb]; Pm=np.zeros((nb,nb-1)); Pm[ix,np.arange(nb-1)]=1; Pm[p,:]=SV[m][ix]; Pms.append(Pm); Mred.append(np.linalg.inv(Pm.T@Ms@Pm))
print('normalisation:',mms,flush=True)
S=np.load('/tmp/resw.npz'); idx=S['idx']; R=S['R']; Om=float(S['Om']); NTT=int(S['NTT']); NTH=R.shape[2]
kf=np.fft.fftfreq(NTT,1/NTT); mf=np.fft.fftfreq(NTH,1/NTH).astype(int)
def b_at(t):
  Rt=np.einsum('ikm,k->im',R,np.exp(1j*kf*Om*t))   # (radii, m-index) complex coefficients of e^{i m theta}
  B=np.zeros((nb,NM),complex)
  for m in range(NM):
    col=np.flatnonzero(mf==m)[0]; Rm=np.zeros(nq,complex); Rm[idx]=Rt[:,col]
    B[:,m]=Bd[0].T@(wq*Rm)
  return B
lam={}
orig=A.discT
def hooked(n,yb): lam[n]=yb.copy(); return orig(n,yb)
A.discT=hooked
w=np.load('/tmp/w_v1.npy')
F.DC.tables(F.NT,F.NT); F.EmvT(w); print('adjoint steps captured',len(lam),flush=True)
tot=0.0; parts=[]; acc=np.zeros((nb,NM),complex)
for n in range(NST):
  B=b_at((n+0.5)*H); dY=np.zeros((nb,NM),complex)
  for m in range(NM): dY[:,m]=Pms[m]@(Mred[m]@(Pms[m].T@B[:,m]))
  c=np.real(np.vdot(lam[n],H*dY)); tot+=c; parts.append(c); acc+=H*dY
parts=np.array(parts); print('w.r (residual windows) = %.4e ; |per-step| max %.2e'%(tot,abs(parts).max()))
np.save('/tmp/rv1.npy',np.array([acc,tot],dtype=object),allow_pickle=True); print('v1.r = %.4e'%tot)

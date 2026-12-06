# 791: phase component of Z2: for directions x, source q_n = -(u_x . grad w_x)(t_n) along the linear trajectory x(t),
# compare kappa-term |w.D2[x,x]|/gamma with |D2[x,x]| (unpropagated, coefficient norm), as in 790.
import numpy as np, sys
src=open('phasepair.py').read().split("S=np.load")[0]; exec(src)
mvec=np.arange(NM); NTH=256; th=2*np.pi*np.arange(NTH)/NTH
def fields(Y):   # physical fields on (nq, NTH): u_r, u_th, w_r, w_th/r  (real field = sum_m c_m Re(Y_m e^{im th}), c_m=1 for 0, 2 else)
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; W=-(P2+P1*ri[:,None]-(mvec**2)*P0*ri[:,None]**2)
  # need d_r w: finite difference across radii is unsafe; use Bd[3]? not loaded -> use w_r from P3 if available
  return P0,P1,W
B3=np.array(d[o_-4*nq*nb+3*nq*nb:o_-4*nq*nb+4*nq*nb]).reshape(nq,nb) if False else None
o3=10+3+M_+3*M_*M_+ND+nq; Bd3=np.array(d[o3+3*nq*nb:o3+4*nq*nb]).reshape(nq,nb)
def tophys(C):   # C (nq,NM) coefficients -> real field (nq,NTH)
  Fm=np.zeros((nq,NTH),complex); Fm[:,:NM]=C; Fm[:,1:NM]*=2; return np.real(np.fft.ifft(Fm,axis=1)*NTH)
def source(Y):
  P0=Bd[0]@Y; P1=Bd[1]@Y; P2=Bd[2]@Y; P3=Bd3@Y
  W=-(P2+P1*ri[:,None]-(mvec**2)*P0*ri[:,None]**2)
  Wr=-(P3+P2*ri[:,None]-P1*(ri**2)[:,None]-(mvec**2)*(P1*(ri**2)[:,None]-2*P0*(ri**3)[:,None]))
  ur=tophys(1j*mvec*P0*ri[:,None]); ut=tophys(-P1); wr=tophys(Wr); wt=tophys(1j*mvec*W*ri[:,None])
  q=-(ur*wr+ut*wt); Q=np.fft.fft(q,axis=1)/NTH; return Q[:,:NM]
lam={}; orig=A.discT
def hooked(n,yb): lam[n]=yb.copy(); return orig(n,yb)
A.discT=hooked
muT=np.load('/tmp/floqcT_vals.npy'); Wv=np.load('/tmp/floqcT_vecs.npy'); kk=np.argmin(abs(muT-0.9574)); w=np.real(Wv[:,kk])
F.DC.tables(F.NT,F.NT); F.EmvT(w); A.discT=orig
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); jph=np.argmin(abs(mu-0.9574)); gam=abs(w@np.real(V[:,jph]))
V2=np.load('/tmp/floqd2_vecs.npy'); mu2=np.load('/tmp/floqd2_vals.npy')
def proj_w(x): return x-(w@x)/(w@w)*w   # enforce the phase condition w.x = 0
dirs={}
for j in range(len(mu)):
  if j==jph or abs(mu[j].imag)>0 and j>0 and np.isclose(mu[j],np.conj(mu[j-1])): continue
  dirs['E mode %.3f%+.3fi'%(mu[j].real,mu[j].imag)]=proj_w(np.real(V[:,j]))
for j in range(0,len(mu2),2): dirs['band %.3f'%abs(mu2[j])]=proj_w(np.real(V2[:,j]))
dirs['phase v_E (w-projected)']=proj_w(np.real(V[:,jph]))
SAVE=[]
for name,x in dirs.items():
  x=x/np.linalg.norm(x[:2*F.nY]); Y0=F.unpackY(x[:2*F.nY]); _,c=F.unpack(x)
  y,co=F.Efwd(Y0,c)   # states not returned by floqc; rerun with cpladj to get states
  _,cc=A.period_fwd(Y0,A.zero_carry()); states=np.concatenate([Y0[None],cc['states']],0)
  tot=0.0; acc=np.zeros((nb,NM),complex)
  for n in range(NST):
    Yh=0.5*(states[n]+states[n+1]); Q=source(Yh); Bm=np.zeros((nb,NM),complex)
    for m in range(NM): Bm[:,m]=Bd[0].T@(wq*Q[:,m])
    dY=np.zeros((nb,NM),complex)
    for m in range(NM): dY[:,m]=Pms[m]@(Mred[m]@(Pms[m].T@Bm[:,m]))
    tot+=np.real(np.vdot(lam[n],H*dY)); acc+=H*dY
  SAVE.append((name,acc.copy(),tot)); np.save('/tmp/z2save.npy',np.array(SAVE,dtype=object),allow_pickle=True)
  print('%-11s |D2| (unprop) %.3e  |w.D2|/gamma %.3e  ratio %.2f'%(name,np.linalg.norm(acc),abs(tot)/gam,abs(tot)/gam/np.linalg.norm(acc)),flush=True)

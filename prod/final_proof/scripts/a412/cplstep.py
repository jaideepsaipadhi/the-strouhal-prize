# 696: per-step coupled Schur map Psi (disc map with periodic exterior), same discretisation as couple_abc
#      (CONV, M01D, GKCONS, DECOMP, DOV=2, X1=100, PERX).  Disc: libdisc per-step; strip: libstrip (C).
#      Coupling: per step, strip first (driven by disc at t_n), then disc with Q[n+1] from the strip at t_{n+1}.
#      Outer iteration over periods only for the exterior periodicity (z0, emission record) and the m=0 edge table A0.
import numpy as np, os, sys, time
os.environ.update(RO='48',MM='64',NTG='256',KO='10',BCR='ext',H='0.1',M='3',K='3',RREF='1.5',PG='10',RWALL='1',GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50')
sys.path.insert(0,'/home/claude/work'); sys.path.insert(0,'/home/claude/work/cstrip')
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc')
from stripbase import make; from lstrip import LStrip; from ldisc import LDisc
f='/tmp/c48U.bin'; cv=os.environ.get('CVF','/tmp/cv48Ud1.bin'); RO=48.
h=np.fromfile(f,np.int64,10); nb,nq,MM,NTG,KO,M,K,NST,ND,KB=h; NM=MM+1
d=np.memmap(f,np.float64,'r'); o=10; Om,_,H=np.array(d[o:o+3]); o+=3+M+3*M*M+ND; ri=np.array(d[o:o+nq]); o+=nq
Bd=[np.array(d[o+k*nq*nb:o+(k+1)*nq*nb]).reshape(nq,nb) for k in range(3)]
rq=1/ri; mv=np.arange(NM); cm=np.where(mv==0,1,2); o_=np.argsort(rq)
CV=open(cv,'rb'); piv=np.fromfile(CV,np.int64,NM); CV.seek(8*NM+8*2*NM*nb); v0p=np.fromfile(CV,np.float64,1)[0]
S=make(x0=36.,x1=100.,Y=12.,h=0.25); Rs=np.hypot(S.X,S.Yg); Ts=np.arctan2(S.Yg,S.X); DOV=2.; RC=RO-DOV
inD=Rs<=RC; Wf=np.clip((Rs-RO)/S.h+0.5,0,1); ob=Wf>0; Rb=Rs[ob]; Tb=Ts[ob]
Em=(RO/Rb)[None,:]**mv[1:,None]*np.exp(-1j*mv[1:,None]*Tb[None,:])/(2*mv[1:,None])*Wf[ob][None,:]; A2=S.h**2/(2*np.pi)
psi_ind=lambda z: np.r_[0,(Em@z[ob])*A2]
def profiles(y):
  P0=Bd[0]@y; P1=Bd[1]@y; w=-(Bd[2]@y+P1*ri[:,None]-(mv**2)[None,:]*P0*ri[:,None]**2); return P0,P1,w
rs=rq[o_]
from scipy.sparse import csr_matrix
def _evm(r,th):
  j=np.clip(np.searchsorted(rs,r)-1,0,len(rs)-2); a=np.clip((r-rs[j])/(rs[j+1]-rs[j]),0,1); n_=len(r)
  return csr_matrix((np.r_[1-a,a],(np.r_[np.arange(n_),np.arange(n_)],np.r_[j,j+1])),shape=(n_,len(rs))),(cm[:,None]*np.exp(1j*mv[:,None]*th[None,:])).T
EVW,EVX=_evm(Rs[inD],Ts[inD])
o2=10+3+M+3*M*M+ND+nq+4*nq*nb; Pw=np.array(d[o2:o2+nb*nq]).reshape(nb,nq); jj=np.argmax(abs(Bd[0]),axis=1); wr=Pw[jj,np.arange(nq)]/Bd[0][np.arange(nq),jj]
oc=Rs>RC; ro_,to_=Rs[oc],Ts[oc]; m_=mv[1:,None]; E_=(RC/ro_[None,:])**m_*np.exp(1j*m_*to_[None,:])
Ar=2*(1j*m_/ro_[None,:])*E_; At=2*(m_/ro_[None,:])*E_; sw=1/(2*np.pi*ro_); sel=rq<RC
cO,sO=np.cos(to_),np.sin(to_)
def drive(y):
  P0,P1,w=profiles(y); zD=np.real(((EVW@w[o_,:])*EVX).sum(1))
  pm=((w[sel][:,1:]*((rq[sel]/RC)[:,None]**mv[None,1:])*wr[sel][:,None]).sum(0))/(2*mv[1:]); G=2*np.pi*(np.real(w[sel,0])*wr[sel]).sum()
  ur=np.real(pm@Ar); ut=np.real(pm@At)+G*sw; ue=np.zeros_like(S.X); ve=np.zeros_like(S.X); ue[oc]=ur*cO-ut*sO; ve[oc]=ur*sO+ut*cO
  return zD,ue,ve
INm=np.zeros_like(Rs,bool); INm[1:-1,1:-1]=True; OWN=INm&(Rs>RC); ANN=OWN&(Rs<=RO); GamM=lambda z,m: z[m].sum()*S.h**2
import os as _os
if _os.environ.get('SMASK')=='1':   # 813: fractional (sub-cell) weight for the r=RO circle in the Kelvin inventory, removes staircase error
  _f=np.clip((Rs-RO)/S.h+0.5,0.0,1.0); ANN=OWN.astype(float)*(1.0-_f)
oo_=np.argsort(rq); last_=oo_[-16:]; xl=rq[last_]; al,bl=xl.min(),xl.max(); cl_=(al+bl)/2; hl=(bl-al)/2+1e-9; Vl=np.polynomial.legendre.legvander((xl-cl_)/hl,15)
GRd=lambda y: 2*np.pi*RO*np.real(-np.polynomial.legendre.Legendre(np.linalg.solve(Vl,(Bd[0]@y)[last_,0])).deriv()((RO-cl_)/hl)/hl)
Uc=0.98; mmC=np.arange(1,NM)[:,None]; xe=S.x[-1]; KH=180; TP=NST*H
def qfar(px,pg):
  if not len(px): return 0
  return np.r_[0,2*((RO/px[None,:])**mmC/(2*mmC)*pg[None,:]).sum(1)/(2*np.pi)/v0p]
def qhist(t,EMS):
  if EMS is None: return 0
  st,g=EMS; g=g-g.mean(); kk=np.arange(1,KH+1); X=xe+Uc*(t-st[:,None]+kk[None,:]*TP)
  return np.r_[0,2*((RO/X.ravel()[None,:])**mmC/(2*mmC)*np.repeat(g,KH)[None,:]).sum(1)/(2*np.pi)/v0p]
S.cons=True; S.bsmask=oc.astype(float); S.ownmask=OWN.astype(float)
LS=LStrip(S,cons=True,bsmask=S.bsmask,ownmask=S.ownmask)
DC=LDisc(f,dict(CVEC=cv,OSEEN=str(RO))); DC._step_api(); DC.tables(NST+1,NST+1)
from m0lib import M0
M0S_=M0(f)

def psi(Y0,NP=12,tol=1e-10,verbose=True,QH=None):
  A0=np.full(NST+1,Y0[piv[0],0]+0j); z0=np.zeros_like(S.X); EMS=None; GKt=None; Qprev=None; t0=time.time(); hist=[]
  for p in range(NP):
    if GKt is not None:
      A0=M0S_.run([Y0]+states,np.real(GKt)/(2*np.pi*RO),Y0)[:,piv[0]]
    for j in range(NST+1): DC.setg(j,A0[j])
    z=np.ascontiguousarray(z0.copy())[None]; lost=0.0; Q=np.zeros((NST+1,NM),complex); GK=np.zeros(NST+1)
    GT0=GRd(Y0)-GamM(z[0],ANN)+GamM(z[0],OWN); GK[0]=GRd(Y0)
    PX=np.zeros(0); PG=np.zeros(0); em_t=[]; em_g=[]; dt=H/2
    Q[0]=2*psi_ind(z[0])/v0p+qfar(PX,PG)+qhist(0.0,EMS); Q[0,0]=0; DC.setq(0,Q[0]); DC.begin(Y0); states=[]; y=Y0
    for n in range(NST):
      zD,ue,ve=drive(y); z[0][inD]=zD; t=n*H; hold=z[0][inD].copy()
      for sub in range(2):
        U_c,_=S.vel(t); flc=(U_c[-1]*z[0][-1]).sum()*S.h*dt; em_t.append(t); em_g.append(flc)
        lost+=LS.step(z,t,dt,ue[None],ve[None])[0]; z[0][inD]=hold; t+=dt
        PX=np.r_[xe,PX+Uc*dt]; PG=np.r_[flc,PG]
      Q[n+1]=2*psi_ind(z[0])/v0p+qfar(PX,PG)+qhist((n+1)*H,EMS); Q[n+1,0]=0
      GK[n+1]=GT0-GamM(z[0],OWN)-lost+GamM(z[0],ANN)
      DC.setq(n+1,Q[n+1]); DC.step(n); y=DC.get(); states.append(y)
    dz=np.linalg.norm(z[0]-z0)/max(np.linalg.norm(z[0]),1e-300); dq=0 if Qprev is None else np.linalg.norm(Q-Qprev)/max(np.linalg.norm(Q),1e-300)
    hist.append((p,dz,dq,y.copy()))
    if verbose: print('period %d: |dz0|/|z| %.2e  |dQ|/|Q| %.2e  |y_T| %.6e  %.0fs'%(p,dz,dq,np.linalg.norm(y),time.time()-t0),flush=True)
    z0=z[0].copy(); EMS=(np.array(em_t),np.array(em_g)); GKt=GK; Qprev=Q
    if p>2 and dz<tol and dq<tol: break
  return y,hist

if __name__=='__main__':
  Y=np.load('/tmp/tv.npy'); y,hist=psi(Y,NP=int(os.environ.get('NP','12')))
  np.save('/tmp/cpl_out.npy',np.array([hh[3] for hh in hist]))
  if os.path.exists('/tmp/ref_out.npy'):
    R=np.load('/tmp/ref_out.npy'); print('vs couple_abc ref: per period',[float('%.2e'%(np.linalg.norm(hh[3]-R)/np.linalg.norm(R))) for hh in hist])

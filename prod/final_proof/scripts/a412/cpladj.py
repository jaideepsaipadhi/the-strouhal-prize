# 728: discrete adjoint of the coupled per-step Schur map Psi (cplstep.py), period by period.
#  period_fwd(Y0, carry) -> (y_T, carry_out): one period of cplstep.psi written as an explicitly linear map of (Y0, carry),
#     carry = dict(z0, emg, GK, states, Qtab): previous period's strip state, emission record, Gamma record, disc states, Q table.
#  period_adj(ybar, cbar_out) -> (Y0bar, cbar_in): its exact transpose w.r.t. Re<.,.> (complex) / plain dot (real).
#  Fixed-point adjoint: iterate cbar <- period_adj(ybar, cbar) ; Psi^* ybar = sum of Y0bar at convergence (see psi_adj).
import numpy as np, os, sys, time, ctypes as C
sys.argv=sys.argv[:1]
import cplstep as CP
from cplstep import *
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
sys.path.insert(0,'/home/claude/work/cstrip'); import lstrip
P_=C.POINTER(C.c_double); L=DC.L
L.disc_stepT.argtypes=[C.c_long,P_,P_]; L.disc_dacc.argtypes=[C.c_int]; L.disc_dget.argtypes=[P_,P_]
lstrip._L.ls_stepT.argtypes=[P_,C.c_long,C.c_double,C.c_double,P_,P_,P_]
NT=NST+1; ny=nb*NM; dt=H/2; N=S.X.size; SH=S.X.shape
CVf=open(cv,'rb'); PIV=np.fromfile(CVf,np.int64,NM); SV=np.fromfile(CVf,np.float64,NM*nb).reshape(NM,nb)
ip=lambda a,b: float(np.real(np.vdot(a,b)))
# ---------------- glue as jax functions on real arrays ----------------
EVWd=jnp.asarray(EVW.toarray()); EVXj=jnp.asarray(EVX); Bdj=[jnp.asarray(b) for b in Bd]; rij=jnp.asarray(ri); mvj=jnp.asarray(mv)
o_j=jnp.asarray(o_); selj=jnp.asarray(np.nonzero(sel)[0]); Arj=jnp.asarray(Ar); Atj=jnp.asarray(At); swj=jnp.asarray(sw)
cOj,sOj=jnp.asarray(cO),jnp.asarray(sO); ocI=np.nonzero(oc.ravel())[0]; inI=np.nonzero(inD.ravel())[0]
def drive_j(yr,yi):
  y=yr+1j*yi; P0=Bdj[0]@y; P1=Bdj[1]@y; w=-(Bdj[2]@y+P1*rij[:,None]-(mvj**2)[None,:]*P0*rij[:,None]**2)
  zD=jnp.real(((EVWd@w[o_j,:])*EVXj).sum(1))
  ws=w[selj]; pm=((ws[:,1:]*((rq[sel]/RC)[:,None]**mv[None,1:])*wr[sel][:,None]).sum(0))/(2*mv[1:]); G=2*np.pi*(jnp.real(ws[:,0])*wr[sel]).sum()
  ur=jnp.real(pm@Arj); ut=jnp.real(pm@Atj)+G*swj
  ue=jnp.zeros(N).at[ocI].set(ur*cOj-ut*sOj); ve=jnp.zeros(N).at[ocI].set(ur*sOj+ut*cOj)
  return zD,ue,ve
EmJ=jnp.asarray(Em); obI=np.nonzero(ob.ravel())[0]
def psiQ_j(z):   # z flat real -> Q row (re, im), m=0 entry zero
  q=jnp.r_[0,(EmJ@z[obI])*A2]*2/v0p; q=q.at[0].set(0); return jnp.real(q),jnp.imag(q)
_last=np.array(last_); _Vl=np.linalg.inv(Vl)
def GRd_j(yr):   # real part of column m=0 enters
  c=_Vl@(jnp.asarray(Bd[0])@yr[:,0])[_last]
  dleg=np.polynomial.legendre.legder(np.eye(16)); xv=(RO-cl_)/hl; vals=np.polynomial.legendre.legval(xv,dleg)  # (16,) derivative values per coef
  return 2*np.pi*RO*(-(jnp.asarray(vals)@c)/hl)
# M0 run in jax
M=M0S_; Mf_Bd=[jnp.asarray(b) for b in M.Bd]; mp=np.arange(NM); eK=None
LUj=jnp.asarray(M.LU); Aexj=jnp.asarray(M.Aex); rM=jnp.asarray(M.r); rsM=jnp.asarray(M.rs); oM=jnp.asarray(M.o_)
import m0lib as M0L
zbB=jnp.asarray(M0L.zb); ubB=jnp.asarray(M0L.ubr); ksj=jnp.asarray(M0L.ksB); mvB=M0L.mvB
def forcing_j(t,y):
  P0=Mf_Bd[0]@y; P1=Mf_Bd[1]@y; P2=Mf_Bd[2]@y; w=-(P2+P1*rij[:,None]-(mp**2)[None,:]*P0*rij[:,None]**2); ur_=1j*mp[None,:]*P0*rij[:,None]
  e=jnp.exp(1j*ksj*M0L.OmB*t)[:,None,None]; Ob=(zbB*e).sum(0); Ub=(ubB*e).sum(0); F=jnp.zeros(nq,complex)
  for j,m in enumerate(mvB):
    if m==0 or abs(m)>=NM: continue
    pm_=-m; pu=ur_[:,pm_] if pm_>0 else jnp.conj(ur_[:,-pm_]); pw=w[:,pm_] if pm_>0 else jnp.conj(w[:,-pm_]); F=F+Ob[j]*pu+Ub[j]*pw
  return jnp.interp(rM,rsM,jnp.real(F)[oM])
def m0run_j(Y0r,Y0i,Str,Sti,GK):   # -> A0 (re, im) (NT,)  ; Str (NST, nb, NM)
  Y0=Y0r+1j*Y0i; Sts=Str+1j*Sti; uR=GK/(2*np.pi*RO)
  u=jnp.interp(rM,rsM,jnp.real(-(Mf_Bd[1]@Y0)[oM,0])); u=u.at[0].set(0).at[-1].set(uR[0])
  allst=jnp.concatenate([Y0[None],Sts],0)
  Fs=jax.vmap(forcing_j)(jnp.arange(NT)*M.H,allst)
  out=[Y0[PIV[0],0]]; Pf=jnp.asarray(M.Pfit[PIV[0]]); Wm=jnp.asarray(M.W)
  def body(u,n):
    Fp,Fn=Fs[n],Fs[n+1]
    for k in range(M.sub):
      a=(k+0.5)/M.sub; rhs=Aexj@u-M.dt*((1-a)*Fp+a*Fn); rhs=rhs.at[0].set(0).at[-1].set((1-(k+1)/M.sub)*uR[n]+((k+1)/M.sub)*uR[n+1]); u=LUj@rhs
    uq=jnp.interp(jnp.asarray(rq),rM,u); return u,Pf@(uq*Wm)
  _,tab=jax.lax.scan(body,u,jnp.arange(NST))
  A0=jnp.concatenate([jnp.array([Y0[PIV[0],0]]),tab+0j]); return jnp.real(A0),jnp.imag(A0)
m0run_jit=jax.jit(m0run_j)
drive_jit=jax.jit(drive_j); psiQ_jit=jax.jit(psiQ_j)
# vjp helpers (jit the vjp closures via linear_transpose of jitted fns)
def vjp(f,*x): return jax.vjp(f,*x)[1]
x0j=(jnp.zeros((nb,NM)),jnp.zeros((nb,NM))); _drvT=jax.jit(lambda ct: vjp(drive_j,*x0j)(ct))
_psiT=jax.jit(lambda ct: vjp(psiQ_j,jnp.zeros(N))(ct)); _grdT=jax.jit(lambda ct: vjp(GRd_j,jnp.zeros((nb,NM)))(ct))
_fT=jax.jit(lambda t,ct: vjp(lambda yr,yi: forcing_j(t,yr+1j*yi),jnp.zeros((nb,NM)),jnp.zeros((nb,NM)))(ct))
from scipy.sparse import csr_matrix as _csr
def _interpM(x,xp):   # matrix of np.interp(x, xp, .)
  j=np.clip(np.searchsorted(xp,x,side='right')-1,0,len(xp)-2); a=np.clip((x-xp[j])/(xp[j+1]-xp[j]),0,1); n_=len(x)
  return _csr((np.r_[1-a,a],(np.r_[np.arange(n_),np.arange(n_)],np.r_[j,j+1])),shape=(n_,len(xp)))
I_r=_interpM(M.r,M.rs); I_q=_interpM(rq,M.r); _PfW=M.Pfit[PIV[0]]*M.W; _LUT=M.LU.T.copy(); _AexT=M.Aex.T.copy()
def m0T(A0b):   # transpose of m0run: A0b (NT,) complex -> (Y0b, statesb, GKb)
  Y0b=np.zeros((nb,NM),complex); stb=np.zeros((NST,nb,NM),complex); uRb=np.zeros(NT); Fb=np.zeros((NT,len(M.r))); ub=np.zeros(len(M.r))
  Y0b[PIV[0],0]+=A0b[0]
  for n in range(NST-1,-1,-1):
    ub+=I_q.T@(_PfW*A0b[n+1].real)
    for k in range(M.sub-1,-1,-1):
      a=(k+0.5)/M.sub; rb=_LUT@ub; uRb[n]+=rb[-1]*(1-(k+1)/M.sub); uRb[n+1]+=rb[-1]*(k+1)/M.sub; rb[0]=0; rb[-1]=0
      ub=_AexT@rb; Fb[n]-=M.dt*(1-a)*rb; Fb[n+1]-=M.dt*a*rb
  uRb[0]+=ub[-1]; ub[0]=0; ub[-1]=0; g=np.zeros(nq); g[o_]=(I_r.T@ub)
  Y0b[:,0]+=-(Bd[1].T@g)
  for n in range(NT):
    yr,yi=_fT(n*M.H,jnp.asarray(Fb[n])); v=np.asarray(yr)+1j*np.asarray(yi)
    if n==0: Y0b+=v
    else: stb[n-1]+=v
  return Y0b,stb,uRb/(2*np.pi*RO)
# ---------------- small hand-linear pieces ----------------
mmv=np.arange(1,NM)
def cfar(n):   # Q[n+1] = cfar(n) @ PG_full (emission index i = 0..2NST-1), real coefficient matrix (NM, 2NST)
  Cm=np.zeros((NM,2*NST)); i=np.arange(2*(n+1)); X=xe+Uc*dt*(2*n+1-i)
  Cm[1:,i]=2*((RO/X[None,:])**mmv[:,None]/(2*mmv[:,None]))/(2*np.pi)/v0p; return Cm
CFAR=[cfar(n) for n in range(NST)]
def chist(t,emt):   # Q = chist @ (g - mean g)
  kk=np.arange(1,KH+1); X=xe+Uc*(t-emt[:,None]+kk[None,:]*TP); Cm=np.zeros((NM,len(emt)))
  Cm[1:]=2*((RO/X[None,:,:])**mmv[:,None,None]/(2*mmv[:,None,None])).sum(2)/(2*np.pi)/v0p; return Cm
EMT=np.repeat(np.arange(NST)*H,2)+np.tile([0,dt],NST)
CHIST=[chist(n*H,EMT) for n in range(NT)]
cen=lambda g: g-g.mean()
UL=[S.vel(t)[0][-1]*S.h*dt for t in EMT]          # flc_i = UL_i . z[-1]
mOWN=OWN.ravel().astype(float)*S.h**2; mANN=ANN.ravel().astype(float)*S.h**2
def fill_m(Y):
  Y=Y.copy()
  for m in range(NM): p=PIV[m]; Y[p,m]=SV[m]@Y[:,m]
  return Y
def fill_mT(Yb):
  Yb=Yb.copy()
  for m in range(NM): p=PIV[m]; t=Yb[p,m]; Yb[p,m]=0; Yb[:,m]+=SV[m]*t
  return Yb
def stripT(zb,t,ueb,veb,lb):
  ZB=np.ascontiguousarray(zb.reshape(1,N)); lstrip._L.ls_stepT(ZB.ctypes.data_as(P_),1,t,dt,ueb.ctypes.data_as(P_),veb.ctypes.data_as(P_),np.array([lb]).ctypes.data_as(P_)); return ZB.ravel()
def discT(n,yb):
  r=np.ascontiguousarray(yb.real.ravel()); i=np.ascontiguousarray(yb.imag.ravel()); L.disc_dacc(1); L.disc_stepT(n,r.ctypes.data_as(P_),i.ctypes.data_as(P_))
  qb=np.zeros(2*NT*NM); gb=np.zeros(2*NT); L.disc_dget(qb.ctypes.data_as(P_),gb.ctypes.data_as(P_))
  return (r+1j*i).reshape(nb,NM),(qb[0::2]+1j*qb[1::2]).reshape(NT,NM),gb[0::2]+1j*gb[1::2]
def zero_carry(): return dict(z0=np.zeros(N),emg=np.zeros(2*NST),GK=np.zeros(NT),states=np.zeros((NST,nb,NM),complex),Qtab=np.zeros((NT,NM),complex))
# ---------------- forward period (linear) ----------------
import os as _os
if _os.environ.get('M0NP','1')=='1':   # 787: numpy m0run (identical math, 6e-14), 32 s -> 4 s per period
  import m0np as _m0np
  _m0run_np,_=_m0np.build(__import__(__name__))
  m0run_jit=lambda Y0r,Y0i,Str,Sti,GK: _m0run_np(Y0r+1j*Y0i,Str+1j*Sti,GK)
  import scipy.sparse as _sp   # 787: numpy drive (identical math, 4e-15), 0.052 -> 0.015 s/call; adjoint still via jax drive_j
  _EVW=_sp.csr_matrix(EVW); _B=[np.asarray(b) for b in Bd]; _ri=np.asarray(ri); _mv=np.asarray(mv); _oj=np.asarray(o_j); _EVX=np.asarray(EVX)
  _selj=np.asarray(selj); _fac=((np.asarray(rq)[sel]/RC)[:,None]**_mv[None,1:])*np.asarray(wr)[sel][:,None]
  _Ar=np.asarray(Arj); _At=np.asarray(Atj); _sw=np.asarray(swj); _ocI=np.asarray(ocI); _cO=np.asarray(cOj); _sO=np.asarray(sOj); _wrs=np.asarray(wr)[sel]
  def drive_jit(yr,yi):
    y=np.asarray(yr)+1j*np.asarray(yi); P0=_B[0]@y; P1=_B[1]@y; w=-(_B[2]@y+P1*_ri[:,None]-(_mv**2)[None,:]*P0*_ri[:,None]**2)
    zD=np.real(((_EVW@w[_oj,:])*_EVX).sum(1)); ws=w[_selj]; pm=(ws[:,1:]*_fac).sum(0)/(2*_mv[1:]); G=2*np.pi*(np.real(ws[:,0])*_wrs).sum()
    ur=np.real(pm@_Ar); ut=np.real(pm@_At)+G*_sw; ue=np.zeros(N); ve=np.zeros(N); ue[_ocI]=ur*_cO-ut*_sO; ve[_ocI]=ur*_sO+ut*_cO; return zD,ue,ve
def period_fwd(Y0,c,A0const=False):
  if A0const: A0=np.full(NT,Y0[PIV[0],0]+0j)
  else: A0r,A0i=m0run_jit(Y0.real,Y0.imag,c['states'].real,c['states'].imag,c['GK']); A0=np.asarray(A0r)+1j*np.asarray(A0i)
  for j in range(NT): DC.setg(j,A0[j]); DC.setq(j,c['Qtab'][j])
  z=c['z0'].copy(); Qt=np.zeros((NT,NM),complex); GK=np.zeros(NT); emg=np.zeros(2*NST); lost=0.0
  GT0=float(GRd_j(Y0.real))-mANN@z+mOWN@z; GK[0]=float(GRd_j(Y0.real))
  Qt[0]=np.asarray(psiQ_jit(z)[0])+1j*np.asarray(psiQ_jit(z)[1])+CHIST[0]@cen(c['emg']); Qt[0,0]=0; DC.setq(0,Qt[0])
  y=fill_m(Y0); y[PIV[0],0]=A0[0]; y[PIV[1:],np.arange(1,NM)]+=Qt[0,1:]
  DC.begin(y); DC.set(y); states=[]
  for n in range(NST):
    zD,ue,ve=[np.asarray(a) for a in drive_jit(y.real,y.imag)]; z[inI]=zD
    for s in range(2):
      i=2*n+s; emg[i]=UL[i].ravel()@z.reshape(SH)[-1]; Z=z.reshape((1,)+SH).copy(); lost+=LS.step(Z,EMT[i],dt,ue[None],ve[None])[0]; z=Z.ravel(); z[inI]=zD
    pr,pi_=psiQ_jit(z); Qt[n+1]=np.asarray(pr)+1j*np.asarray(pi_)+CFAR[n]@emg+CHIST[n+1]@cen(c['emg']); Qt[n+1,0]=0
    GK[n+1]=GT0-mOWN@z-lost+mANN@z
    DC.setq(n+1,Qt[n+1]); DC.step(n); y=DC.get(); states.append(y)
  return y,dict(z0=z,emg=emg,GK=GK,states=np.array(states),Qtab=Qt)
# ---------------- adjoint period ----------------
def period_adj(yb_final,cb):
  """cb: bars of this period's carry OUT (z0=z_end, emg, GK, states, Qtab).  Returns Y0bar and bars of carry IN."""
  Y0b=np.zeros((nb,NM),complex); cin=zero_carry()
  Qb=cb['Qtab'].copy(); Gb=np.zeros(NT,complex); stb=cb['states'].copy(); stb[-1]+=yb_final
  zb=cb['z0'].copy(); emgb=cb['emg'].copy(); GKb=cb['GK'].copy(); GT0b=GKb[1:].sum(); Lrun=0.0
  yb=np.zeros((nb,NM),complex)
  for n in range(NST-1,-1,-1):
    yb=yb+stb[n]; yb,qb,gb=discT(n,yb); Gb+=gb
    Qb[:n+2]+=qb[:n+2]; cin['Qtab'][n+2:]+=qb[n+2:]          # rows > n+1 were read from the previous period's table
    q=Qb[n+1].copy(); q[0]=0
    zb+=np.asarray(_psiT((jnp.asarray(q.real),jnp.asarray(q.imag)))[0]); emgb+=CFAR[n].T@q.real; cin['emg']+=cen(CHIST[n+1].T@q.real)
    g=GKb[n+1]; zb+=(-mOWN+mANN)*g; Lrun-=g
    ueb=np.zeros(N); veb=np.zeros(N); holdb=np.zeros(len(inI))
    for s in (1,0):
      i=2*n+s; holdb+=zb[inI]; zb[inI]=0; zb=stripT(zb,EMT[i],ueb,veb,Lrun)
      zr=zb.reshape(SH).copy(); zr[-1]+=UL[i]*emgb[i]; zb=zr.ravel()
    zDb=holdb+zb[inI]; zb[inI]=0
    yr,yi=_drvT((jnp.asarray(zDb),jnp.asarray(ueb),jnp.asarray(veb))); yb=yb+np.asarray(yr)+1j*np.asarray(yi)
  # begin, Q[0], GT0, GK[0]
  Qb[0,1:]+=yb[PIV[1:],np.arange(1,NM)]; Gb[0]+=yb[PIV[0],0]; yb[PIV[0],0]=0; Y0b+=fill_mT(yb)
  q=Qb[0].copy(); q[0]=0; zb+=np.asarray(_psiT((jnp.asarray(q.real),jnp.asarray(q.imag)))[0]); cin['emg']+=cen(CHIST[0].T@q.real)
  zb+=(-mANN+mOWN)*GT0b; Y0b+=np.asarray(_grdT(GT0b+GKb[0])[0])
  a,b_,c_=m0T(Gb); Y0b+=a; cin['states']+=b_; cin['GK']+=c_
  cin['z0']+=zb
  return Y0b,cin

def psi_fwd(Y0,NP=14,tol=1e-11,verbose=True):
  DC.tables(NT,NT); c=zero_carry(); yp=None
  for p in range(NP):
    y,c=period_fwd(Y0,c,A0const=(p==0)); d=np.inf if yp is None else np.linalg.norm(y-yp)/np.linalg.norm(y); yp=y
    if verbose: print('fwd period %d  |dy|/|y| %.2e'%(p,d),flush=True)
    if d<tol: break
  return y
def psi_adj(yb,NP=14,tol=1e-11,verbose=True):
  """Psi^* yb at the converged periodic fixed point: iterate carried bars cb <- period_adj(yb, cb), sum Y0 bars of the
     (geometrically convergent) adjoint Neumann series is NOT needed: at the fixed point each sweep returns the full Y0bar."""
  cb=zero_carry(); Yp=None
  for p in range(NP):
    Y0b,cb=period_adj(yb,cb); d=np.inf if Yp is None else np.linalg.norm(Y0b-Yp)/np.linalg.norm(Y0b); Yp=Y0b
    if verbose: print('adj period %d  |dY0b|/|Y0b| %.2e'%(p,d),flush=True)
    if d<tol: break
  return Y0b

# ---------------- 729: Anderson acceleration of the period fixed points ----------------
_KEYS=['z0','emg','GK','states','Qtab']
def c2v(c): return np.concatenate([np.ascontiguousarray(c[k]).view(np.float64).ravel() if np.iscomplexobj(c[k]) else c[k].ravel() for k in _KEYS])
_shp={'z0':((N,),False),'emg':((2*NST,),False),'GK':((NT,),False),'states':((NST,nb,NM),True),'Qtab':((NT,NM),True)}
def v2c(v):
  c={}; o=0
  for k in _KEYS:
    sh,cx=_shp[k]; n=int(np.prod(sh))*(2 if cx else 1); a=v[o:o+n]; o+=n
    c[k]=(a.view(np.complex128) if cx else a).reshape(sh).copy()
  return c
def anderson(G,v0,m=4,NP=30,tol=1e-11,verbose=True,tag=''):
  """type-II Anderson on f=G(x)-x, memory-light: Gram matrix of residual differences, no dense difference arrays."""
  X=[];F=[]; x=v0; aux=None
  for k in range(NP):
    gx,aux=G(x); f=gx-x; r=np.linalg.norm(f)/max(np.linalg.norm(gx),1e-300); del x
    if verbose: print('%s AA it %d  |G(x)-x|/|G(x)| %.2e'%(tag,k,r),flush=True)
    if r<tol: return gx,aux,k
    X.append(gx); F.append(f); X=X[-(m+1):]; F=F[-(m+1):]
    n=len(F)-1
    if n==0: x=gx.copy(); continue
    Gm=np.zeros((n,n)); b=np.zeros(n)
    for i in range(n):
      di=F[i+1]-F[i]; b[i]=di@f
      for j in range(i,n): Gm[i,j]=Gm[j,i]=di@(F[j+1]-F[j])
      del di
    g=np.linalg.lstsq(Gm+1e-14*np.trace(Gm)*np.eye(n),b,rcond=None)[0]
    x=gx.copy()
    for i in range(n): x-=g[i]*(X[i+1]-X[i])
  return gx,aux,NP
def psi_fwd_aa(Y0,**kw):
  DC.tables(NT,NT); _,c=period_fwd(Y0,zero_carry(),A0const=True)
  def G(v): y,c=period_fwd(Y0,v2c(v)); return c2v(c),y
  _,y,k=anderson(G,c2v(c),tag='fwd',**kw); return y
def psi_adj_aa(yb,**kw):
  def G(v): Y0b,cb=period_adj(yb,v2c(v)); return c2v(cb),Y0b
  _,Y0b,k=anderson(G,c2v(zero_carry()),tag='adj',**kw); return Y0b

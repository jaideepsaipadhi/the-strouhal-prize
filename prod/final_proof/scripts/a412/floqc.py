# 744: Floquet multipliers of the COUPLED linearized dynamics (disc + strip + exterior memory + m=0 edge solver).
# Extended one-period map E:(Y, carry) -> (y_end, carry_out); 'states' carry compressed to the m=0 forcing profiles it feeds.
import numpy as np, sys, os, time
import cpladj as A
from cpladj import *
import jax, jax.numpy as jnp
Nr=len(M.r); DIAG=[]
def m0run_F(Y0r,Y0i,Fprev,GK):
  Y0=Y0r+1j*Y0i; uR=GK/(2*np.pi*RO)
  u=jnp.interp(rM,rsM,jnp.real(-(Mf_Bd[1]@Y0)[oM,0])); u=u.at[0].set(0).at[-1].set(uR[0])
  Fs=jnp.concatenate([forcing_j(0.0,Y0)[None],Fprev],0)
  Pf=jnp.asarray(M.Pfit[PIV[0]]); Wm=jnp.asarray(M.W)
  def body(u,n):
    Fp,Fn=Fs[n],Fs[n+1]
    for k in range(M.sub):
      a=(k+0.5)/M.sub; rhs=Aexj@u-M.dt*((1-a)*Fp+a*Fn); rhs=rhs.at[0].set(0).at[-1].set((1-(k+1)/M.sub)*uR[n]+((k+1)/M.sub)*uR[n+1]); u=LUj@rhs
    uq=jnp.interp(jnp.asarray(rq),rM,u); return u,Pf@(uq*Wm)
  _,tab=jax.lax.scan(body,u,jnp.arange(NST))
  A0=jnp.concatenate([jnp.array([Y0[PIV[0],0]]),tab+0j]); return jnp.real(A0),jnp.imag(A0)
m0F=jax.jit(m0run_F); forc=jax.jit(forcing_j)
def Efwd(Y0,c):
  A0r,A0i=m0F(Y0.real,Y0.imag,c['F'],c['GK']*(0.0 if os.environ.get('NOGK')=='1' else 1.0)); A0=np.asarray(A0r)+1j*np.asarray(A0i)
  for j in range(NT): DC.setg(j,A0[j]); DC.setq(j,c['Qtab'][j])
  z=c['z0'].copy(); Qt=np.zeros((NT,NM),complex); GK=np.zeros(NT); emg=np.zeros(2*NST); lost=0.0
  g0=float(GRd_j(Y0.real)); GT0=g0-mANN@z+mOWN@z; GK[0]=g0
  pr,pi_=psiQ_jit(z); Qt[0]=np.asarray(pr)+1j*np.asarray(pi_)+CHIST[0]@cen(c['emg']); Qt[0,0]=0; DC.setq(0,Qt[0])
  y=fill_m(Y0); y[PIV[0],0]=A0[0]; y[PIV[1:],np.arange(1,NM)]+=Qt[0,1:]
  DC.begin(y); DC.set(y); F=np.zeros((NST,Nr))
  for n in range(NST):
    zD,ue,ve=[np.asarray(a) for a in drive_jit(y.real,y.imag)]; z[inI]=zD
    for s in range(2):
      i=2*n+s; emg[i]=UL[i].ravel()@z.reshape(SH)[-1]; Z=z.reshape((1,)+SH).copy(); lost+=LS.step(Z,EMT[i],dt,ue[None],ve[None])[0]; z=Z.ravel(); z[inI]=zD
    pr,pi_=psiQ_jit(z); Qt[n+1]=np.asarray(pr)+1j*np.asarray(pi_)+CFAR[n]@emg+CHIST[n+1]@cen(c['emg']); Qt[n+1,0]=0
    GK[n+1]=GT0-mOWN@z-lost+mANN@z
    DC.setq(n+1,Qt[n+1]); DC.step(n); y=DC.get(); F[n]=np.asarray(forc((n+1)*M.H,y))
  return y,dict(z0=z,emg=emg,GK=GK,F=F,Qtab=Qt)

# 767: INLINE m=0 edge solve: step the 1-D edge solver alongside the disc, with forcing from the CURRENT state
# (one-step lag H instead of one-period lag) and u_theta(R) from the current Kelvin GK. Removes the waveform-relaxation lag.
MISM=[]
RESGL=[]
def Efwd_inline(Y0,c):
  Pf=np.asarray(M.Pfit[PIV[0]]); Wm=np.asarray(M.W); Aex=np.asarray(Aexj); LU=np.asarray(LUj)
  z=c['z0'].copy(); Qt=np.zeros((NT,NM),complex); GK=np.zeros(NT); emg=np.zeros(2*NST); lost=0.0
  g0=float(GRd_j(Y0.real)); GT0=g0-mANN@z+mOWN@z; GK[0]=g0; nogk=0.0 if os.environ.get('NOGK')=='1' else 1.0
  u=np.interp(rM,rsM,np.real(-(np.asarray(Mf_Bd[1])@Y0)[oM,0])); u[0]=0; u[-1]=nogk*GK[0]/(2*np.pi*RO)
  pr,pi_=psiQ_jit(z); Qt[0]=np.asarray(pr)+1j*np.asarray(pi_)+CHIST[0]@cen(c['emg']); Qt[0,0]=0
  for j in range(NT): DC.setq(j,c['Qtab'][j])
  KELV=os.environ.get('KELV')=='1'; V1P=0.6666666666666666   # 772: m=0 slope pivot (CVF dtn file), psi_r(R) = -u_theta(R) = -Kelvin, implicit GBC row
  DC.setg(0,(-nogk*GK[0]/(2*np.pi*RO)/V1P) if KELV else Y0[PIV[0],0]); DC.setq(0,Qt[0])
  y=fill_m(Y0); y[PIV[1:],np.arange(1,NM)]+=Qt[0,1:]
  if KELV: y[PIV[0],0]=-nogk*GK[0]/(2*np.pi*RO)/V1P
  DC.begin(y); DC.set(y); F=np.zeros((NST,Nr)); Fc=np.asarray(forc(0.0,y))
  for n in range(NST):
    zD,ue,ve=[np.asarray(a) for a in drive_jit(y.real,y.imag)]; z[inI]=zD
    lost_prev=lost; IMPL=os.environ.get('IMPL')=='1'; z_s=z.copy(); lost_s=lost; zD_s,ue_s,ve_s=zD,ue,ve
    def strip(zD,ue,ve):
      global _emg_tmp
      zz=z_s.copy(); ll=lost_s; zz[inI]=zD_s
      for s_ in range(2):
        i=2*n+s_; a=(s_+0.5)/2 if IMPL else 0.0
        zDa=(1-a)*zD_s+a*zD; uea=(1-a)*ue_s+a*ue; vea=(1-a)*ve_s+a*ve
        emg[i]=UL[i].ravel()@zz.reshape(SH)[-1]; Z=zz.reshape((1,)+SH).copy(); ll+=LS.step(Z,EMT[i],dt,uea[None],vea[None])[0]; zz=Z.ravel(); zz[inI]=zDa
      return zz,ll
    z,lost=strip(zD,ue,ve)
    pr,pi_=psiQ_jit(z); Qt[n+1]=np.asarray(pr)+1j*np.asarray(pi_)+CFAR[n]@emg+CHIST[n+1]@cen(c['emg']); Qt[n+1,0]=0
    GK[n+1]=GT0-mOWN@z-(lost_prev if os.environ.get('LOSTLAG')=='1' else lost)+mANN@z
    DIAG.append((GT0,float(mOWN@z),float(lost),float(mANN@z)))
    SYNC=os.environ.get('SYNC')=='1'   # 778: inventory refreshed from post-step disc; edge uses extrapolated GK
    if SYNC: GK[n+1]=GK[n]+(GK[n]-GK[n-1] if n>0 else 0.0)
    uR0=nogk*GK[n]/(2*np.pi*RO); uR1=nogk*GK[n+1]/(2*np.pi*RO)
    SELFK=os.environ.get('SELFK')=='1'   # 812: Kelvin edge swirl from the exact circulation flux at r=R: d u(R)/dt = nu*L u(R) - F(R)
    if SELFK:
      if n==0: _uRs=[nogk*GK[0]/(2*np.pi*RO)]
      uR0=_uRs[0]
      def _Lu(uu):
        rr=np.asarray(rM); h1=rr[-1]-rr[-2]; upp=(2*uu[-1]-5*uu[-2]+4*uu[-3]-uu[-4])/h1**2; up=(3*uu[-1]-4*uu[-2]+uu[-3])/(2*h1)
        return upp+up/rr[-1]-uu[-1]/rr[-1]**2
      uR1=uR0+M.H*(float(os.environ.get('VK','1'))*M.nu*_Lu(u)-Fc[-1])
    SK2=os.environ.get('SELFK')=='2'   # 812b: u(R) evolved by the 1-D PDE row itself (one-sided, backward Euler) = implicit circulation flux
    if SK2 and n==0:
      global _LU2
      rr=np.asarray(rM); h1=rr[-1]-rr[-2]; Nn=len(rr); Aim2=np.linalg.inv(LU).copy(); row=np.zeros(Nn)
      row[-1]=2/h1**2+3/(2*h1)/rr[-1]-1/rr[-1]**2; row[-2]=-5/h1**2-4/(2*h1)/rr[-1]; row[-3]=4/h1**2+1/(2*h1)/rr[-1]; row[-4]=-1/h1**2
      Aim2[-1]=-M.dt*M.nu*row; Aim2[-1,-1]+=1.0; _LU2=np.linalg.inv(Aim2)
    def edge(u0,Fa,Fb):
      uu=u0.copy()
      for k in range(M.sub):
        a=(k+0.5)/M.sub; rhs=Aex@uu-M.dt*((1-a)*Fa+a*Fb); rhs[0]=0
        if SK2: rhs[-1]=uu[-1]-M.dt*((1-a)*Fa[-1]+a*Fb[-1]); uu=_LU2@rhs
        else: rhs[-1]=(1-(k+1)/M.sub)*uR0+((k+1)/M.sub)*uR1; uu=LU@rhs
      return uu
    un=u.copy(); yn=y.copy(); Fn1=Fc
    for it in range(1+int(os.environ.get('PC','0'))):   # PC>0: predictor-corrector, CN forcing (F_n, F_{n+1})
      fz=0.0 if os.environ.get('NOF')=='1' else 1.0; u=edge(un,fz*Fc,fz*Fn1); uq=np.interp(np.asarray(rq),rM,u)
      if KELV: DC.setg(n+1,-uR1/V1P)
      elif os.environ.get('RELAX'):   # 773: single m=0 dynamics: psi0(R) pivot relaxed toward Kelvin edge swirl
        kap=float(os.environ['RELAX']); iE=int(np.argmax(np.asarray(M.rs))); B1=np.asarray(M.Bd[1])[iE]
        DC.setg(n+1,y[PIV[0],0]+kap*M.H*(uR1+B1@y[:,0]))
      elif os.environ.get('EDGEV')=='1':   # 771: pivot chosen so the disc's u_theta = -psi_r at the outermost quad radius equals the 1-D/Kelvin value there
        iE=int(np.argmax(np.asarray(M.rs))); B1=np.asarray(M.Bd[1])[iE]; p0=PIV[0]; yc=y[:,0]; uE=np.interp(float(np.asarray(M.rs)[iE]),np.asarray(rM),u)
        DC.setg(n+1,(-uE-(B1@yc-B1[p0]*yc[p0]))/B1[p0])
      else: DC.setg(n+1,Pf@(uq*Wm))
      DC.setq(n+1,Qt[n+1]); DC.set(yn); DC.step(n); y=DC.get(); Fn1=np.asarray(forc((n+1)*M.H,y))
      if SELFK: uR1=uR0+M.H*(float(os.environ.get('VK','1'))*0.5*M.nu*(_Lu(un)+_Lu(u))-0.5*(Fc[-1]+Fn1[-1]))
      if os.environ.get('KINST')=='2':
        _P0,_P1,_w=CP.profiles(y); uR1=nogk*2*np.pi*float((np.real(_w[:,0])*CP.wr).sum())/(2*np.pi*RO)
      if os.environ.get('MISM')=='1':
        iE_=int(np.argmax(np.asarray(M.rs))); rE_=float(np.asarray(M.rs)[iE_]); B1_=np.asarray(M.Bd[1])[iE_]
        MISM.append((n,it,float(np.real(-B1_@y[:,0])),float(np.interp(rE_,np.asarray(rM),u))))
      if os.environ.get('IMPL')=='1' and it<int(os.environ.get('PC','0')):   # 810: re-drive the strip from the new disc state (CN-averaged), refresh Qt/GK
        zD1,ue1,ve1=[np.asarray(a) for a in drive_jit(y.real,y.imag)]; z,lost=strip(zD1,ue1,ve1)
        pr,pi_=psiQ_jit(z); Qt[n+1]=np.asarray(pr)+1j*np.asarray(pi_)+CFAR[n]@emg+CHIST[n+1]@cen(c['emg']); Qt[n+1,0]=0
        GK[n+1]=GT0-mOWN@z-lost+mANN@z; uR1=nogk*GK[n+1]/(2*np.pi*RO)
    if os.environ.get('M0BLK')=='1':   # 776: the 1-D swirl solver IS the disc's m=0 block: overwrite m=0 with psi0 = -int_1^r u dr
      global _PB0
      if '_PB0' not in globals() or _PB0 is None: _PB0=np.linalg.pinv(np.asarray(M.Bd[0]))
      rMa=np.asarray(rM); ps=-np.concatenate([[0.0],np.cumsum(0.5*(u[1:]+u[:-1])*np.diff(rMa))])
      y=y.copy(); y[:,0]=_PB0@np.interp(np.asarray(M.rs),rMa,ps); DC.set(y); Fn1=np.asarray(forc((n+1)*M.H,y))
    if SYNC:
      zD2,_,_=[np.asarray(a) for a in drive_jit(y.real,y.imag)]; z[inI]=zD2; GK[n+1]=GT0-mOWN@z-lost+mANN@z
    if SELFK: _uRs[0]=uR1; GK[n+1]=uR1*2*np.pi*RO/max(nogk,1e-300)
    if os.environ.get('SELFK')=='2': GK[n+1]=u[-1]*2*np.pi*RO
    if os.environ.get('KINST')=='1':   # 813b: instantaneous Kelvin: disc circulation inside RC + strip annulus RC<r<=RO (no inventory, no 'lost')
      _P0,_P1,_w=CP.profiles(y); GK[n+1]=2*np.pi*float((np.real(_w[CP.sel,0])*CP.wr[CP.sel]).sum())+float(mANN@z)
    if os.environ.get('KINST')=='2':   # 814: Stokes: Gamma(R) = enclosed disc vorticity (body circulation 0 by no-slip)
      _P0,_P1,_w=CP.profiles(y); GK[n+1]=2*np.pi*float((np.real(_w[:,0])*CP.wr).sum())
    if os.environ.get('RESG')=='1':   # 834: residual of the exact circulation-flux equation at r=R along the model trajectory
      def _Lr(uu):
        rr=np.asarray(rM); h1=rr[-1]-rr[-2]; upp=(2*uu[-1]-5*uu[-2]+4*uu[-3]-uu[-4])/h1**2; up=(3*uu[-1]-4*uu[-2]+uu[-3])/(2*h1)
        return upp+up/rr[-1]-uu[-1]/rr[-1]**2
      RESGL.append(((u[-1]-un[-1])/M.H, M.nu*0.5*(_Lr(un)+_Lr(u)), 0.5*(Fc[-1]+Fn1[-1]), u[-1]))
    Fc=Fn1; F[n]=Fc
  return y,dict(z0=z,emg=emg,GK=GK,F=F,Qtab=Qt)
if os.environ.get('INLINE')=='1': Efwd=Efwd_inline
# packing (real)
idx=[np.r_[0:PIV[m],PIV[m]+1:nb] for m in range(NM)]
def packY(Y): Z=np.stack([Y[idx[m],m] for m in range(NM)]).ravel(); return np.r_[Z.real,Z.imag]
nY=NM*(nb-1)
def unpackY(v):
  z=(v[:nY]+1j*v[nY:2*nY]).reshape(NM,nb-1); Y=np.zeros((nb,NM),complex)
  for m in range(NM): Y[idx[m],m]=z[m]
  return fill_m(Y)
KEYS=[('z0',(N,),0),('emg',(2*NST,),0),('GK',(NT,),0),('F',(NST,Nr),0),('Qtab',(NT,NM),1)]
def pack(Y,c): return np.concatenate([packY(Y)]+[np.r_[c[k].real.ravel(),c[k].imag.ravel()] if cx else c[k].ravel() for k,sh,cx in KEYS])
def unpack(v):
  Y=unpackY(v[:2*nY]); o=2*nY; c={}
  for k,sh,cx in KEYS:
    n=int(np.prod(sh))*(2 if cx else 1); a=v[o:o+n]; o+=n
    c[k]=(a[:n//2]+1j*a[n//2:]).reshape(sh) if cx else a.reshape(sh).copy()
  return Y,c
if __name__=='__main__':
  from scipy.sparse.linalg import LinearOperator, eigs
  DC.tables(NT,NT); n_=len(pack(np.zeros((nb,NM),complex),dict(z0=np.zeros(N),emg=np.zeros(2*NST),GK=np.zeros(NT),F=np.zeros((NST,Nr)),Qtab=np.zeros((NT,NM),complex))))
  print('extended dim',n_,flush=True); cnt=[0]; t0=time.time()
  def mv(v):
    cnt[0]+=1; Y,c=unpack(v); y,co=Efwd(Y,c); w=pack(y,co)
    if cnt[0]%5==0: print('  matvec %d %.0fs'%(cnt[0],time.time()-t0),flush=True)
    return w
  vals,vecs=eigs(LinearOperator((n_,n_),matvec=mv,dtype=float),k=int(os.environ.get('KF','20')),which='LM',ncv=int(os.environ.get('NCV','45')),tol=1e-6)
  o=np.argsort(-abs(vals)); vals=vals[o]; np.save('/tmp/floqc_vals.npy',vals); np.save('/tmp/floqc_vecs.npy',vecs[:,o])
  print('coupled |mu|:',np.array2string(abs(vals),precision=4)); print('arg/2pi:',np.array2string(np.angle(vals)/2/np.pi,precision=3)); print('(%d matvecs, %.0fs)'%(cnt[0],time.time()-t0))

# ---------------- 746: adjoint of the extended map E ----------------
import inspect
def m0T_F(A0b):   # like cpladj.m0T but returns bars of the carried forcing F (n>=1) instead of states
  Y0b=np.zeros((nb,NM),complex); uRb=np.zeros(NT); Fb=np.zeros((NT,Nr)); ub=np.zeros(Nr)
  Y0b[PIV[0],0]+=A0b[0]
  for n in range(NST-1,-1,-1):
    ub+=A.I_q.T@(A._PfW*A0b[n+1].real)
    for k in range(M.sub-1,-1,-1):
      a=(k+0.5)/M.sub; rb=A._LUT@ub; uRb[n]+=rb[-1]*(1-(k+1)/M.sub); uRb[n+1]+=rb[-1]*(k+1)/M.sub; rb[0]=0; rb[-1]=0
      ub=A._AexT@rb; Fb[n]-=M.dt*(1-a)*rb; Fb[n+1]-=M.dt*a*rb
  uRb[0]+=ub[-1]; ub[0]=0; ub[-1]=0; g=np.zeros(nq); g[o_]=(A.I_r.T@ub)
  Y0b[:,0]+=-(Bd[1].T@g)
  yr,yi=A._fT(0.0,jnp.asarray(Fb[0])); Y0b+=np.asarray(yr)+1j*np.asarray(yi)
  return Y0b,Fb[1:].copy(),uRb/(2*np.pi*RO)
_src=inspect.getsource(A.period_adj).replace('def period_adj(','def _padjE(')
_src=_src.replace("cin=zero_carry()","cin=zero_carry(); cin['states']=np.zeros((NST,Nr))")
_src=_src.replace("a,b_,c_=m0T(Gb)","a,b_,c_=m0T_F(Gb)")
A.m0T_F=m0T_F; A.Nr=Nr; exec(_src,vars(A)); _padjE=A._padjE
def Eadj(yb,cb):
  """(Y_T bar, carry-out bars with F) -> (Y0 bar, carry-in bars with F)"""
  st=np.zeros((NST,nb,NM),complex)
  for n in range(NST):
    yr,yi=A._fT((n+1)*M.H,jnp.asarray(cb['F'][n])); st[n]=np.asarray(yr)+1j*np.asarray(yi)
  cbs=dict(z0=cb['z0'],emg=cb['emg'],GK=cb['GK'],states=st,Qtab=cb['Qtab'])
  Y0b,cin=_padjE(yb,cbs); cin['F']=cin.pop('states'); return Y0b,cin
def packT_Y(Yb):   # transpose of unpackY (z -> filled Y): Yb -> z-bar (real packed)
  Yb=fill_mT(Yb); Z=np.stack([Yb[idx[m],m] for m in range(NM)]).ravel(); return np.r_[Z.real,Z.imag]
def unpackT_Y(zb):  # transpose of packY (Y -> z): z-bar -> Y bar (pivot entries 0)
  z=(zb[:nY]+1j*zb[nY:2*nY]).reshape(NM,nb-1); Y=np.zeros((nb,NM),complex)
  for m in range(NM): Y[idx[m],m]=z[m]
  return Y
def EmvT(w):   # transpose of the packed operator v -> pack(E(unpack(v)))
  yb=unpackT_Y(w[:2*nY]); _,cb=unpack(np.r_[np.zeros(2*nY),w[2*nY:]])
  Y0b,cin=Eadj(yb,cb); return np.r_[packT_Y(Y0b),pack(np.zeros((nb,NM),complex),cin)[2*nY:]]
def Emv(v): Y,c=unpack(v); y,co=Efwd(Y,c); return pack(y,co)

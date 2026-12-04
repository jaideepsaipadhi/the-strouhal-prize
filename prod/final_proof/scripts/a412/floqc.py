# 744: Floquet multipliers of the COUPLED linearized dynamics (disc + strip + exterior memory + m=0 edge solver).
# Extended one-period map E:(Y, carry) -> (y_end, carry_out); 'states' carry compressed to the m=0 forcing profiles it feeds.
import numpy as np, sys, os, time
import cpladj as A
from cpladj import *
import jax, jax.numpy as jnp
Nr=len(M.r)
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
  A0r,A0i=m0F(Y0.real,Y0.imag,c['F'],c['GK']); A0=np.asarray(A0r)+1j*np.asarray(A0i)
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

# 819: Hessian-vector product of q_i(h) = v_i . D2E[h,h] (z2 convention) via jax gradient of the source + sourced cpladj adjoint
import numpy as np, os, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64',True)
src=open('z2bil.py').read(); exec(src.split("orig=A.discT; LAMS=[]")[0])
IW=[int(s) for s in os.environ.get('IW','1').split(',')]
orig=A.discT; LAMS=[]
for i in IW:
  lam={}
  def hooked(n,yb,lam=lam): lam[n]=np.asarray(yb).astype(np.complex128); return orig(n,yb)
  A.discT=hooked; w=np.load('/tmp/w_v%d.npy'%i); F.DC.tables(F.NT,F.NT); F.EmvT(w); A.discT=orig; LAMS.append(lam); print('lam',i,flush=True)
mv=jnp.arange(NM); jB=[jnp.asarray(Bd[k]) for k in range(3)]; jB3=jnp.asarray(Bd3); jri=jnp.asarray(ri); jwq=jnp.asarray(wq)
OPS=[jnp.asarray(Pms[m]@Mred[m]@Pms[m].T@Bd[0].T) for m in range(NM)]
def jtophys(C):
  Fm=jnp.zeros((nq,NTH),complex).at[:,:NM].set(C); Fm=Fm.at[:,1:NM].multiply(2); return jnp.real(jnp.fft.ifft(Fm,axis=1)*NTH)
def jfields(Y):
  P0=jB[0]@Y; P1=jB[1]@Y; P2=jB[2]@Y; P3=jB3@Y
  W=-(P2+P1*jri[:,None]-(mv**2)*P0*jri[:,None]**2)
  Wr=-(P3+P2*jri[:,None]-P1*(jri**2)[:,None]-(mv**2)*(P1*(jri**2)[:,None]-2*P0*(jri**3)[:,None]))
  return jtophys(1j*mv*P0*jri[:,None]),jtophys(-P1),jtophys(Wr),jtophys(1j*mv*W*jri[:,None])
def jbil(Ya,Yb):
  a=jfields(Ya); b=jfields(Yb); q=-0.5*(a[0]*b[2]+a[1]*b[3]+b[0]*a[2]+b[1]*a[3])
  Q=(jnp.fft.fft(q,axis=1)/NTH)[:,:NM]
  return jnp.stack([OPS[m]@(jwq*Q[:,m]) for m in range(NM)],1)
def fscal(Zr,Zi,Y,lamn): dY=jbil(Y,Zr+1j*Zi); return jnp.real(jnp.vdot(lamn,H*dY))
gradZ=jax.jit(jax.grad(fscal,argnums=(0,1)))
def traj(x):
  Y0=F.unpackY(x[:2*F.nY]); _,cc=A.period_fwd(Y0,A.zero_carry()); return np.concatenate([Y0[None],cc['states']],0)
def hvp(x,k):
  ST=traj(x); lamd=LAMS[k]; inj=np.zeros_like(ST)
  for n in range(NST):
    Yt=jnp.asarray(0.5*(ST[n]+ST[n+1])); gr,gi=gradZ(jnp.zeros((nb,NM)),jnp.zeros((nb,NM)),Yt,jnp.asarray(lamd[n]))
    g=2*(np.asarray(gr)+1j*np.asarray(gi)); inj[n]+=0.5*g; inj[n+1]+=0.5*g     # d/dZ of 2-linear form, midpoint split
  cb=A.zero_carry(); cb['states']=inj[1:].copy(); Y0b,_=A.period_adj(np.zeros((nb,NM),complex),cb); Y0b=Y0b+inj[0]
  return 0.5*F.packT_Y(Y0b)
def qval(x,k):
  ST=traj(x); t=0.0
  for n in range(NST): Yt=jnp.asarray(0.5*(ST[n]+ST[n+1])); t+=float(jnp.real(jnp.vdot(jnp.asarray(LAMS[k][n]),H*jbil(Yt,Yt))))
  return t
if os.environ.get('TEST')=='1':
  rng=np.random.default_rng(0); x=np.load('/tmp/v1raw.npy'); x=x/np.linalg.norm(x[:2*F.nY]); x[2*F.nY:]=0
  q=qval(x,0); Hx=hvp(x,0); print('check: q(x)=%.6e  x.Hx=%.6e'%(q,x[:2*F.nY]@Hx[:2*F.nY]),flush=True)

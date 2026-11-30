import os
src=open('tneum.py').read().split("rng=np.random")[0]
os.environ['WB']='1'; exec(src); S1=dict(FA=FA,FAh=FAh,T=T,Th=Th,Ub=Ub.copy())
del os.environ['WB']; exec(src); S0=dict(FA=FA,FAh=FAh,T=T,Th=Th,Ub=Ub.copy())
print('max |Ub_W - Ub_sim| = %.4f'%np.abs(S1['Ub']-S0['Ub']).max())
th=np.linspace(-np.pi,np.pi,181,endpoint=False); Rc=48.
px=Rc*np.cos(th); py=Rc*np.sin(th); Xr=Xg.ravel(); Yr=Yg.ravel(); area=Qw**2
dX=px[:,None]-Xr[None,:]; dY=py[:,None]-Yr[None,:]; r2=dX**2+dY**2
Ku=(-dY/(2*np.pi*r2))*area; Kv=(dX/(2*np.pi*r2))*area; del dX,dY,r2
ph=np.exp(1j*(-k*Om)*Xr); inl=np.where(Xr<=R0+1e-9)[0]
def mk(S):
  M=spl.LinearOperator((N,N),matvec=lambda v:v+S['T'](v),dtype=complex); Mh=spl.LinearOperator((N,N),matvec=lambda v:v+S['Th'](v),dtype=complex)
  f=lambda g: Wi*spl.gmres(M,Wt*S['FA'].solve(Wi*g),rtol=1e-10,restart=200,maxiter=50)[0]
  fh=lambda z: Wi*S['FAh'].solve(Wt*spl.gmres(Mh,Wi*z,rtol=1e-10,restart=200,maxiter=50)[0])
  return f,fh
f1,f1h=mk(S1); f0,f0h=mk(S0)
def emb(b): g=np.zeros(N,complex); g[inl]=b; return g
def Op(b): om=(f1(emb(b))-f0(emb(b)))*ph; return np.r_[Ku@om,Kv@om]
def Oph(z): om=(Ku.T@z[:len(px)]+Kv.T@z[len(px):])*np.conj(ph); return (f1h(om)-f0h(om))[inl]
rng=np.random.default_rng(7); v=rng.standard_normal(len(inl))+0j; v/=np.linalg.norm(v)
for it in range(12): u=Oph(Op(v)); s=np.linalg.norm(u); v=u/s
print('k=%d: ||boundary map(W base) - map(similarity base)|| ~ %.4f'%(k,np.sqrt(s)))

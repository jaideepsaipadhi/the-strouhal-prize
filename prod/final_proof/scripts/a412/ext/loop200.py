import numpy as np, sys, os, time
src=open('tneum.py').read().split("rng=np.random")[0]
k=int(sys.argv[1]); XC=float(sys.argv[2]); XE=float(sys.argv[3]); X0=float(os.environ.get('X0','36'))
def box(a,b):
  ns={}; sys.argv=['tneum.py',str(k),str(a),str(b)]; exec(src,ns); return ns
os.environ['PH']='1'; os.environ['WB']='1'
B1=box(X0,XC); B2=box(XC,XE)
import scipy.sparse.linalg as spl
def solve(B,f):   # physical-envelope forcing f (unweighted) -> envelope omega
  N=B['N']; M=spl.LinearOperator((N,N),matvec=lambda v:v+B['T'](v),dtype=complex)
  w=B['Wt']*B['FA'].solve(f); u,_=spl.gmres(M,w,rtol=1e-9,restart=200,maxiter=50); return B['Wi']*u
kap=-k*B1['Om']
X1r,Y1r=B1['Xg'].ravel(),B1['Yg'].ravel(); X2r,Y2r=B2['Xg'].ravel(),B2['Yg'].ravel()
sel=np.where((np.abs(Y1r)<=12)&(X1r<XC-60))[0]   # production targets in box1 (exclude its own sponge zone)
a2=(B2['Qw']**2).astype(np.float32)
Ku=np.empty((len(sel),len(X2r)),np.float32); Kv=np.empty_like(Ku)
for i0 in range(0,len(sel),500):
  s=sel[i0:i0+500]; dX=(X1r[s,None]-X2r[None,:]).astype(np.float32); dY=(Y1r[s,None]-Y2r[None,:]).astype(np.float32); r2=dX*dX+dY*dY
  Ku[i0:i0+500]=-dY/(2*np.pi*r2)*a2; Kv[i0:i0+500]=dX/(2*np.pi*r2)*a2
dOx=B1['dOx'].ravel(); dOy=B1['dOy'].ravel()
# inflow: box1 last interior column (before sponge) value -> box2 first column source U/dx
nx1=len(B1['x']); ny=len(B1['y']); x2=B2['x']; i2=np.where(X2r<=x2[0]+1e-9)[0]
cut=np.argmin(np.abs(B1['x']-(XC-60)))
def L(om1):
  a=om1.reshape(nx1,ny)[cut]          # envelope at x = XC-60 (just before box1 sponge); carried to XC by base transport (phase only)
  f2=np.zeros(B2['N'],complex); f2[i2]=a*(1/(x2[1]-x2[0]))*np.exp(1j*kap*0)
  om2=solve(B2,f2)*np.exp(1j*kap*X2r)                       # physical
  u=Ku@om2.astype(np.complex64); v=Kv@om2.astype(np.complex64)
  f1=np.zeros(B1['N'],complex); f1[sel]=-(dOx[sel]*u+dOy[sel]*v)*np.exp(-1j*kap*X1r[sel])
  return solve(B1,f1)
rng=np.random.default_rng(8); v=rng.standard_normal(B1['N'])+0j; v/=np.linalg.norm(v); lam=0
for it in range(12):
  w=L(v); lam_new=np.vdot(v,w); v=w/np.linalg.norm(w); print(it,'loop |ratio| %.4g  rayleigh %.4g'%(np.linalg.norm(w),abs(lam_new)),flush=True)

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
def solveh(B,z):
  N=B['N']; Mh=spl.LinearOperator((N,N),matvec=lambda v:v+B['Th'](v),dtype=complex)
  u,_=spl.gmres(Mh,B['Wi']*z,rtol=1e-9,restart=200,maxiter=50); return B['FAh'].solve(B['Wt']*u)   # adjoint of solve (unweighted f -> envelope om)
W1,W2=B1['Wt'],B2['Wt']; hx2=x2[1]-x2[0]
def Op(g):     # weighted strip forcing g -> weighted far omega
  om1=solve(B1,B1['Wi']*g); a=om1.reshape(nx1,ny)[cut]; f2=np.zeros(B2['N'],complex); f2[i2]=a/hx2; return W2*solve(B2,f2)
def Oph(z):
  r=solveh(B2,W2*z)[i2]/hx2; y=np.zeros(B1['N'],complex); y.reshape(nx1,ny)[cut]=r; return B1['Wi']*solveh(B1,y)
rng=np.random.default_rng(10); v=rng.standard_normal(B1['N'])+0j; v/=np.linalg.norm(v)
for it in range(10): u=Oph(Op(v)); s=np.linalg.norm(u); v=u/s
print('k=%d cut %g: ||B^-1 D A^-1|| (strip forcing -> far omega, W-L2) ~ %.1f'%(k,XC-60,np.sqrt(s)))

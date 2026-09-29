# 125: weighted-SUP (12/83 proof norm N(v)=sup W|v|) induced norm of 113's K = S B (ref B, with pressure),
# per harmonic k.  Exact discrete l^inf(W) operator norm = max_i W_i sum_j |K^m_ij| / W_j  (all rows, or stride).
# Rows of K^m via adjoint banded solves: row_i(K^m) = conj( (K^H)^m e_i ).  float, IND.
# usage: python emk_sup.py R1 k ref [mmax=1] [res=1] [stride=1] [Fscale=1]
import sys,time,json,numpy as np
sys.path.insert(0,__file__.rsplit('/',1)[0]); import wknp_ops as wo
from wknp_ops import Grid,Kop,nu,Om
R1=float(sys.argv[1]); k=int(sys.argv[2]); ref=sys.argv[3]
mmax=int(sys.argv[4]) if len(sys.argv)>4 else 1
res=float(sys.argv[5]) if len(sys.argv)>5 else 1.0
stride=int(sys.argv[6]) if len(sys.argv)>6 else 1
if len(sys.argv)>7: wo.F=1.36*float(sys.argv[7]); wo.A=wo.F/np.sqrt(4*np.pi*nu)
th=1j*(np.sqrt(1+4j*nu*k*Om)-1)/(2*nu); ell=1/th.imag; lam=2*np.pi/(k*Om)
L=min(300., max(3*ell, 25*lam, 20.)); hx=max(L/320, min(lam/14,1.0))/res
if len(sys.argv)>8: L=float(sys.argv[8]); hx=min(lam/14,1.0)/res
Y=max(15.,4*np.sqrt(4*nu*(R1+L))); hy0=min(0.25,max(0.1,0.1*np.sqrt(8/k)))/res; ny=int(44*res)
t0=time.time(); g=Grid(R1,L,hx,Y,ny,hy0); Ko=Kop(g,k,ref); n=Ko.n
X=np.r_[g.X1.ravel(),g.X2.ravel()]; Yy=np.r_[g.Y1.ravel(),g.Y2.ravel()]
r=np.hypot(X,Yy); W=np.sqrt((1+r)*(1+r-X)); iW=1/W
BH=Ko.B.conj().T.tocsr()
def KH_block(V):  # V: (n,b)
    Z=np.zeros((Ko.N,V.shape[1]),complex); Z[:n]=V
    Zp=Z[Ko.perm]; x,info=Ko.gbtrs(Ko.lub,Ko.kl,Ko.ku,Zp,Ko.piv,trans=2)
    out=np.empty_like(x); out[Ko.perm]=x; return BH@out[:n]
near=np.where((X<R1+min(15.,L/3))&(abs(Yy)<6))[0]; rows=np.union1d(np.arange(0,n,stride),near[::max(1,stride//8)]); print('rows',len(rows),'LU+setup',round(time.time()-t0,1),file=sys.stderr); best={m:(0.,-1) for m in range(1,mmax+1)}; bs=384
rs_all={m:np.zeros(len(rows)) for m in range(1,mmax+1)}
for b0 in range(0,len(rows),bs):
    idx=rows[b0:b0+bs]; V=np.zeros((n,len(idx)),complex); V[idx,np.arange(len(idx))]=1
    for m in range(1,mmax+1):
        V=KH_block(V)                      # column c = conj(row idx_c of K^m)
        rs=W[idx]*(np.abs(V).T@iW); rs_all[m][b0:b0+len(idx)]=rs
out=dict(R1=R1,k=k,ref=ref,res=res,stride=stride,F=wo.F,L=L,hx=g.hx,nx=g.nx,ny=ny,Y=Y,n=n)
for m in range(1,mmax+1):
    i=int(np.argmax(rs_all[m])); j=rows[i]
    out['S%d'%m]=float(rs_all[m][i]); out['S%d_root'%m]=float(rs_all[m][i]**(1/m))
    out['argmax%d'%m]=[float(X[j]),float(Yy[j]),'u1' if j<g.n1 else 'u2']
xb=np.linspace(R1,R1+L,11); 
for m in range(1,mmax+1):
    xr=X[rows]; out['prof%d'%m]=[round(float(rs_all[m][(xr>=xb[i])&(xr<xb[i+1])].max()),4) for i in range(10)]
    ax=np.abs(Yy[rows]); out['prof_axis%d'%m]=[round(float(rs_all[m][(xr>=xb[i])&(xr<xb[i+1])&(ax<3)].max()),4) for i in range(10)]
out['sec']=round(time.time()-t0,1); print(json.dumps(out)); sys.stdout.flush()

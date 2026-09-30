# 182 v31: locate the L_w eigenvalue behind x(k=2,3) on N192 (exterior blended flow, wall at r=1)
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os
sys.argv=[sys.argv[0]]+sys.argv[1:]
from ke_resolvent import ops, thom, fields, interp
import lr_near
RD,hx0,Nth,k=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); Om=0.4365431628; lr_near.Om=Om
HERE=os.path.dirname(os.path.abspath(__file__))
zf=sorted(f for f in os.listdir(HERE) if f.startswith(f'db_orbit_R{RD:g}_') and f.endswith(f'_N{Nth}.npz'))[0]; z=np.load(zf)
xi0,th0=z['xi'],z['th']; Rg=np.exp(xi0)[:,None]; TH=th0[None,:]
t=np.clip((np.log(Rg)-np.log(28.9))/np.log(34.7/28.9),0,1); cw=3*t*t-2*t**3
PSe=Rg*np.sin(TH); F=fields(xi0,th0,PSe+cw*(z['PS0']-PSe),cw*z['OM0'])
Uf=lambda X,T: tuple(interp(xi0,th0,F[q],np.minimum(X,xi0[-1]),T) for q in ('px','pt','wx','wt'))
n=int(round(np.log(RD)/hx0)); hx=np.log(RD)/n; hth=2*np.pi/Nth; xi=hx*np.arange(n+1); m=n-1; N=m*Nth
O=ops(n,Nth,hx,hth); Bx,Bxx=thom(n,Nth,hx,xi); X=np.repeat(xi[1:n],Nth); T=np.tile(hth*np.arange(Nth),m)
J=lr_near.Jac(Uf,0,n,Nth,hx,hth,xi,X,T,O,Bx,Bxx); S0=sp.bmat([[J[0],J[1]],[J[2],J[3]]],format='csc').astype(complex)
Mass=sp.bmat([[sp.csr_matrix((N,N)),None],[None,sp.diags(np.exp(2*X))]],format='csc').astype(complex)
# L_k = S0 - i k Om Mass (convention: Jac(k) = Jac(0) + ikOm*Mass-type); verify numerically
Jk=lr_near.Jac(Uf,k,n,Nth,hx,hth,xi,X,T,O,Bx,Bxx); Sk=sp.bmat([[Jk[0],Jk[1]],[Jk[2],Jk[3]]],format='csc').astype(complex)
D=(Sk-S0); s=(D.diagonal()[N:]/np.exp(2*X)).mean(); print('shift per Mass =',s)
lu=sla.splu(Sk.tocsc()); ev,V=sla.eigs(sla.LinearOperator(Sk.shape,matvec=lambda v: lu.solve(Mass@v),dtype=complex),k=4,which='LM',tol=1e-8,maxiter=5000)
for e,v in zip(ev,V.T):
    w=np.abs(v[N:]).reshape(m,Nth).sum(1); w/=w.sum(); r=np.exp(xi[1:n]); rc=(w*r).sum()
    print(f'dist mu={1/e:.4g}  |dist|={abs(1/e):.3g}  vorticity-weighted mean r={rc:.2f}  mass in r<5: {w[r<5].sum():.2f}')

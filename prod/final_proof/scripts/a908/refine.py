"""914: exact representation of a file on a finer nested mesh (knots of the file must be knots of the new mesh, angular intervals a multiple).   refine.py FILE rkNEW.npy nxNEW OUT"""
import sys,numpy as np;_a=sys.argv[1:];sys.argv=['x'];from absorb import *
q=dict(np.load(_a[0]));r1=np.load(_a[1]);n1=int(_a[2]);n0=int(q['nxi']);r0=q['rk'];assert n1%n0==0 and all(abs(r1-v).min()<=1e-13*v for v in r0)
for i,v in enumerate(r0): r1[np.argmin(abs(r1-v))]=v
def rows(X,odd): return np.concatenate([X[:,:1]+X[:,1:2],X[:,2:-2],X[:,-2:-1]+X[:,-1:]],1) if odd else X[:,1:-1]
def red(tx,n): NX=n+PD;return np.array([tx[i+1:i+PD+1].sum()/PD for i in range(NX)])
kt=lambda r:np.r_[[np.log(r[0])]*PD,np.log(r),[np.log(r[-1])]*PD].astype(LD);xt=lambda n:np.r_[[0]*PD,np.arange(n+1),[n]*PD].astype(LD)/n;t0,t1,x0,x1=kt(r0),kt(r1),xt(n0),xt(n1);g=np.array([t1[i+1:i+PD+1].sum()/PD for i in range(len(t1)-PD-1)]);g[0]=t1[0];g[-1]=t1[-1];gx=red(x1,n1);C=q['c'][0];o=np.zeros((len(g),n1+PD-2,C.shape[2]),LD);R0,R1=full(t0,PD,g),full(t1,PD,g)
for par in (0,1):
    cl=[a for a in range(C.shape[2]) if ((a+1)//2)%2==par and abs(C[:,:,a]).max()>0]
    if not cl: continue
    px=np.r_[LD(0),gx[2:-2],LD(1)] if par else gx[1:-1];X0,X1=rows(full(x0,PD,px),par),rows(full(x1,PD,px),par)
    for a in cl:
        F=R0@C[:,:,a].astype(LD)@X0.T;o[:,:,a]=solve(X1,solve(R1,F).T).T
        if a==0: o[:2,:,a]=0
q.update(c=o[None].astype(float),rk=r1,nxi=n1);np.savez(_a[3],**q);print('refined',_a[0],'->',_a[3],o.shape,'largest coefficient %.3g (old %.3g)'%(abs(o).max(),abs(C).max()))

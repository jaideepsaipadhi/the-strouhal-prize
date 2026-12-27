import sys,os
sys.argv=['orb9.py',*sys.argv[1:4],'0','/dev/null'];os.environ.setdefault('KB','1');os.environ.pop('EPS',None);src=open('ub9.py').read();exec(src[src.index("exec(open('orb9.py')"):src.index("for e0 in range(0,ne,CHK_):\n    e1=min(ne,e0+CHK_);s=slice")].replace("exec(open('orb9.py').read().split(\"if __name__=='__main__':\\n    Q0=\")[0])","exec(open('orb9.py').read().split(\"if __name__=='__main__':\\n    Q0=\")[0])",1))
Z=np.load(os.environ['GF']);B0=G.B[0];wq=np.repeat(hr,NQ)*np.tile(g_w,ne)/2;ix=np.arange(ne)[:,None]+np.arange(PD+1);ev=lambda c:np.einsum('eqa,eas->eqs',B0,c[ix],optimize=True).reshape(-1,G.ns);ab=np.zeros((PD+1,G.NR));Tx_=G.geo(G.rho,G.xi)[2]
for a in range(PD+1): [np.add.at(ab[c],np.arange(ne)+a,(B0[:,:,a]*B0[:,:,a+c]*wq.reshape(ne,NQ)).sum(1)) for c in range(PD+1-a)]
for k in KS:
    g=Z['g%d'%k];e1_=int(np.argmin(abs(rk-KEN[k])));lo,hi=2,e1_;bb=np.zeros((G.NR,G.ns),g.dtype)
    for a in range(PD+1): np.add.at(bb,np.arange(ne)+a,np.einsum('eq,eqs->es',B0[:,:,a]*wq.reshape(ne,NQ),g.reshape(ne,NQ,-1)))
    A=ab[:,lo:hi].copy()
    for c in range(1,PD+1): A[c,hi-lo-c:]=0
    p=np.zeros_like(bb);p[lo:hi]=cho_solve_banded((cholesky_banded(A,lower=True),True),bb[lo:hi]);g1=g-ev(p)
    # integrate over the whole mesh, also beyond the end
    q1,T1=cumr(g1,ne);q0,T0=cumr(q1,ne)
    r=G.r[:,0]
    print('k=%d end r=%.1f'%(k,rk[e1_]))
    # size of g by region near the end, relative to (ik Om omega) scale
    for a,b in ((.5*rk[e1_],.8*rk[e1_]),(.8*rk[e1_],.95*rk[e1_]),(.95*rk[e1_],rk[e1_]),(rk[e1_],rk[-1])):
        m=(r>a)&(r<b);print('   r %.0f-%.0f: |rho| max %.1e, |(1-P)g|/(r^2 Tx) max %.1e'%(a,b,abs(g[m]/(G.r[m]**2*Tx_[m])).max(),abs(g1[m]/(G.r[m]**2*Tx_[m])).max()))
    for w0 in (rk[e1_]*.5,rk[e1_]*.8):
        # best linear function for q0 on an interior window
        m=(r>rk[e1_]*.3)&(r<w0);x=G.rho[m];wt=wq[m];m0,m1,m2=wt.sum(),wt@x,wt@x**2;s0,s1=wt@q0[m],(wt*x)@q0[m];be=(m0*s1-m1*s0)/(m0*m2-m1**2);al=(s0-be*m1)/m0
        E1=T1-be;E0=T0-al-be*np.log(rk[-1]);print('   linear part fitted on r in (%.0f,%.0f): |e1| max %.2e, |e0| max %.2e ; e1 at x-nodes (theta r): '%(rk[e1_]*.3,w0,abs(E1).max(),abs(E0).max())+' '.join('%.1f:%.1e'%(G.th[int(np.argmin(abs(r-rk[e1_])))][j]*rk[e1_],abs(E1[j])) for j in range(3,G.ns,60)))
    np.savez('/tmp/w913/e_%d.npz'%k,E1=E1,E0=E0,xi=G.xi,th=G.th[int(np.argmin(abs(r-rk[e1_])))])

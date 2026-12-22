import sys;from space import *
K=int(sys.argv[1]);ks=eval(sys.argv[2]);S=Space(K);cp,Om=orbit(K);cm=np.zeros_like(cp);cm[K]=cp[K];gc.set_phase_ref(S.S,cp);x0=gc.pack_x(cm,Om,S.S)
R0=type('Q',(),dict(C=S.C,K=K,M=S.M,n=S.n,W=S.W))();P=PC(R0,Om,ks,adj=True);t=time.time();G=S.gram();GS=S.gram('S');print('gram %.0fs'%(time.time()-t))
for k in ks:
    rng=np.random.default_rng(k);z=np.zeros(S.N,complex);d=S.dims[k];z[S.sl(k)]=rng.standard_normal(d)+(1j*rng.standard_normal(d) if k else 0)
    c=S.coef(z)
    f,_=S.J(x0,z);h=P.Av(k,z[S.sl(k)]);w=np.zeros_like(z);w[S.sl(k)]=P.solve(k,f[S.sl(k)]);w=S.proj(S.coef(w))
    oth=np.linalg.norm(np.delete(f,np.arange(S.off[k],S.off[k+1])))/np.linalg.norm(f)
    print('k=%d block vs gal %.1e  leak to other k %.1e  I-PJ0: H1 %.1e  H2 %.1e'%(k,np.linalg.norm(f[S.sl(k)]-h)/np.linalg.norm(h),oth,S.norm(G,w-z)/S.norm(G,z),S.norm(G+GS,w-z)/S.norm(G+GS,z)),flush=True)
    a=rng.standard_normal(d)+1j*rng.standard_normal(d);b=rng.standard_normal(d)+1j*rng.standard_normal(d);p=np.vdot(a,P.solve(k,b));q=np.vdot(P.solveH(k,a),b);x=P.solveH(k,a);print('   adjoint',abs(p-q)/abs(p),' AH solve',np.linalg.norm(P.AHv(k,x)-a)/np.linalg.norm(a))

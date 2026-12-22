from common import *;from pc import PC
R=Reduced(SPEC%1,r_d=8.0,M_in=96,n=40,s=1.2,m0=16);cp,Om=orbit(1);P=PC(R,Om,[0,1,2,3,4,5,6,12],refine=1,adj=True);rng=np.random.default_rng(0)
for k in P.F:
    d=P.cls(k)[-1];a,b,e=[rng.standard_normal(d)+1j*rng.standard_normal(d) for _ in range(3)];x=P.solve(k,b);p=np.vdot(a,x);q=np.vdot(P.solveH(k,a),b);print(k,'adjoint mismatch %.1e'%(abs(p-q)/abs(p)),'err %.1e'%(np.linalg.norm(P.solve(k,P.Av(k,e))-e)/np.linalg.norm(e)))

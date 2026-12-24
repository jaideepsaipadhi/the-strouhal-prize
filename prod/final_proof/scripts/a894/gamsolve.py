"""frozen-closure responses y = A E dg on g5 for several closure perturbations, and the reduced feedback matrix on span{U,V} (X-norm of 897)"""
from space import *
K=10;z=np.load(OUT+'/orbit_s1.npz');gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,padK(z['c'],K),float(z['Om']),refine=1);S=X.S;X.G=X.G1+S.gram('W');M=S.M;ti=S.C.basis.trace_idx
def rows(gA,gB):
    r=np.zeros(S.N,complex)
    for k in range(K+1):
        for t,g in ((ti[0],gA),(ti[1],gB)):
            s=cl(k);e=g[10+k].copy()
            if t==ti[0]: e[M]=0
            o=S.o[s];r[S.off[k]+o[t]:S.off[k]+o[t+1]]=S.V[s][t].conj().T@e
    r[S.sl(0)]=r[S.sl(0)].real;return r
def op(u): y,p=X.J(u[0],u[1]);return X.Pinv(y),p
tw=np.array([1.]+[2.]*K)
def pk(z_): return np.array([np.sqrt((z_[S.sl(k)].conj()@X.Gap((z_,0.))[0][S.sl(k)]).real/(2 if k else 1)) for k in range(K+1)])
L=lambda p:np.load(p);src={}
for T in 'UV': q=L('/tmp/gamma_%s.npz'%T);src[T]=(q['gA'],q['gB'])
a,b,l=L('/tmp/cpl6/gin.npz'),L('/tmp/cpl7/g.npz'),L('/tmp/cplL/g.npz');src['r']=(b['gA']-a['gA'],b['gB']-a['gB']);src['lag']=(l['gA']-b['gA'],l['gB']-b['gB'])
Md={};nX={'U':5168.,'V':971.}
for T in 'UV': q=L('/tmp/mode%s_g5.npz'%T);Md[T]=(S.proj(q['c'])/nX[T],float(q['om'])/nX[T])
Y={};fn=OUT+'/gamsolve.npz'
for n,(gA,gB) in src.items():
    b_=(X.Pinv(rows(gA,gB)),0.);nb=np.sqrt(X.ip(b_,X.Gap(b_)))
    if nb==0: continue
    x,_,_,h=gmres(op,X.ip,X.Gap,b_,1e-3,40,lambda *a:None);Y[n]=x;print('%-4s |y|_X l2 %.3e  l1 %.3e  its %d dOm %.1e'%(n,np.sqrt(X.ip(x,X.Gap(x))),(pk(x[0])*tw).sum(),len(h),x[1]),flush=True)
    np.savez(fn,**{'z_'+k:v[0] for k,v in Y.items()},**{'o_'+k:v[1] for k,v in Y.items()})
B=[Md['U'],Md['V']];GB=[X.Gap(v) for v in B];Gm=np.array([[X.ip(u,g) for g in GB] for u in B]);co=lambda y:np.linalg.solve(Gm,[X.ip(y,g) for g in GB])
print('mode norms/overlap',np.round(Gm,3));T=np.array([co(Y['U']),co(Y['V'])]).T;print('feedback matrix on (U,V):\n',np.round(T,3),'\n eig',np.linalg.eigvals(T))
for n in 'UV':
    c=co(Y[n]);r=(Y[n][0]-c[0]*B[0][0]-c[1]*B[1][0],Y[n][1]-c[0]*B[0][1]-c[1]*B[1][1]);print('A E Gamma %s: part outside span %.3f'%(n,np.sqrt(X.ip(r,X.Gap(r)))))
F=np.linalg.inv(np.eye(2)-T);print('(I-T)^-1 =\n',np.round(F,3),' norm %.2f'%np.linalg.norm(F,2))
for n in ('r',):
    c=F@co(Y[n]);y=(Y[n][0]+c[0]*Y['U'][0]+c[1]*Y['V'][0],Y[n][1]+c[0]*Y['U'][1]+c[1]*Y['V'][1]);print('predicted full correction for the current mismatch: l1 %.3e (coefs %s)'%((pk(y[0])*tw).sum(),c));np.savez(OUT+'/pred_corr.npz',c=S.coef(y[0]),om=y[1],coef=c)

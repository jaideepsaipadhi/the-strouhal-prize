"""901: flow change caused by a change of the closure data: y = (I - A E Gamma)^{-1} A E dg on g5, Gamma = rank 2 on {U,V} (900).  usage: gres.py name=new.npz,old.npz ..."""
import sys;sys.path.insert(0,'../a894')
from space import *
K=10;z=np.load(OUT+'/'+os.environ.get('ORBF','orbit_s3.npz'));gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,padK(z['c'],K),float(z['Om']),refine=1);S=X.S;X.G=X.G1+S.gram('W');M=S.M;ti=S.C.basis.trace_idx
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
def pk(z_): G=X.Gap((z_,0.))[0];return np.array([np.sqrt((z_[S.sl(k)].conj()@G[S.sl(k)]).real/(2 if k else 1)) for k in range(K+1)])
q=np.load(OUT+'/gamsolve.npz');nX={'U':5168.,'V':971.};B=[];YG=[]
for T in 'UV': m=np.load('/tmp/mode%s_g5.npz'%T);B.append((S.proj(m['c'])/nX[T],float(m['om'])/nX[T]));YG.append((q['z_'+T],float(q['o_'+T])))
GB=[X.Gap(v) for v in B];Gm=np.array([[X.ip(u,g) for g in GB] for u in B]);co=lambda y:np.linalg.solve(Gm,[X.ip(y,g) for g in GB]);F=np.linalg.inv(np.eye(2)-np.array([co(y) for y in YG]).T)
for a in sys.argv[1:]:
    n,p=a.split('=');new,old=[np.load(f) for f in p.split(',')];b=(X.Pinv(rows(new['gA']-old['gA'],new['gB']-old['gB'])),0.)
    x,_,_,h=gmres(op,X.ip,X.Gap,b,1e-3,40,lambda *a:None);c=F@co(x);y=x[0]+c[0]*YG[0][0]+c[1]*YG[1][0];d=x[1]+c[0]*YG[0][1]+c[1]*YG[1][1]
    print('%-14s frozen closure: l1 %.3e | with Gamma: l1 %.3e  L2 %.3e  dOm %.1e  U,V parts %.1e %.1e  per k %s'%(n,(pk(x[0])*tw).sum(),(pk(y)*tw).sum(),np.sqrt(X.ip((y,d),X.Gap((y,d)))),d,c[0],c[1],' '.join('%.0e'%v for v in pk(y)[:5])),flush=True)
    if n.startswith('jump'):                                                  # closure data for the next Newton solve: new g + Gamma*(predicted orbit change)
        G=[np.load('/tmp/gamma_%s.npz'%T) for T in 'UV'];o={g:new[g]+c[0]*G[0][g]+c[1]*G[1][g] for g in ('gA','gB')};np.savez('/tmp/%s_gin.npz'%n,K=new['K'],M=new['M'],Om=new['Om'],D=new['D'],**o);np.savez('/tmp/%s_y.npz'%n,c=S.coef(y),om=d,coef=c)

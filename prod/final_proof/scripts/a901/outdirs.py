"""902: adversarial directions for the outer feedback A E Gamma.  stage a: y_D = A f_D for force blobs near the outlet (K=10), normalised to |y|_X=1, saved with packed orbit+eps*y.
 stage b: from W runs base/D: Gamma y = (g_D-g_base)/eps, then A E Gamma y (frozen closure) and its parts on / off span{U,V}."""
import sys;sys.path.insert(0,'../a894')
from space import *
K=10;ORB=OUT+'/orbit_s5.npz';z=np.load(ORB);gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,padK(z['c'],K),float(z['Om']),refine=1);S=X.S;X.G=X.G1+S.gram('W');C=S.C;M=S.M;ti=C.basis.trace_idx;rq,wq=np.asarray(C.rq),np.asarray(C.wq)
def op(u): y,p=X.J(u[0],u[1]);return X.Pinv(y),p
nrm=lambda u:np.sqrt(X.ip(u,X.Gap(u)))
def solve(b): return gmres(op,X.ip,X.Gap,b,1e-3,40,lambda *a:None)[0]
nX={'U':5168.,'V':971.};B=[]
for T in 'UV': m=np.load('/tmp/mode%s_g5.npz'%T);B.append((S.proj(m['c'])/nX[T],float(m['om'])/nX[T]))
GB=[X.Gap(v) for v in B];Gm=np.array([[X.ip(u,g) for g in GB] for u in B]);co=lambda y:np.linalg.solve(Gm,[X.ip(y,g) for g in GB])
off=lambda y,c:(y[0]-c[0]*B[0][0]-c[1]*B[1][0],y[1]-c[0]*B[0][1]-c[1]*B[1][1])
D={'d1':(1,'y',44.,1.5),'d0':(0,'x',44.,1.5),'e1':(1,'y',20.,1.5)};EPS=1e-3
if sys.argv[1]=='a':
    NT=2048;th=2*np.pi*np.arange(NT)/NT;E=np.exp(-1j*np.outer(np.arange(-M,M+1),th))/NT;out={}
    for n,(k,dr,x0,s) in D.items():
        xx=rq[:,None]*np.cos(th);yy=rq[:,None]*np.sin(th);g=np.exp(-((xx-x0)**2+yy**2)/s**2);a,b=(g*np.sin(th),g*np.cos(th)) if dr=='y' else (g*np.cos(th),-g*np.sin(th));Fr,Ft=(a@E.T).T,(b@E.T).T
        nf=np.sqrt(((abs(Fr)**2+abs(Ft)**2)*2*np.pi*rq*wq).sum()*(2 if k else 1));R=np.zeros((2*M+1,C.n),complex)
        for i in range(0,len(rq),16):
            r=rq[i:i+16];Ar,At=C.test_fields(r);w=2*np.pi*r*wq[i:i+16];R+=np.einsum('mrj,mr->mj',Ar.conj(),Fr[:,i:i+16]*w)+np.einsum('mrj,mr->mj',At.conj(),Ft[:,i:i+16]*w)
        nz=np.arange(2*M+1)!=M;R[nz,ti[0]]=0;R[:,ti[1]]=0;q=np.zeros(S.N,complex);q[S.sl(k)]=S.mulH(S.V,cl(k),R)/nf
        if k==0: q[S.sl(0)]=q[S.sl(0)].real
        y=solve((X.Pinv(q),0.));c=co(y);nn=nrm(y);print('%s k=%d blob at x=%g: gain %.1f ; parts on U,V %.2f %.2f, off %.2f'%(n,k,x0,nn,c[0]/nn,c[1]/nn,nrm(off(y,c))/nn),flush=True)
        yc=S.coef(y[0])/nn;om=y[1]/nn;cc=padK(z['c'],K)+EPS*yc;np.savez('/tmp/dir_%s_orb.npz'%n,x=gc.pack_x(cc,float(z['Om'])+EPS*om,SPEC%K));np.savez('/tmp/dir_%s.npz'%n,c=yc,om=om)
else:
    PR=sys.argv[2] if len(sys.argv)>2 else '/tmp/cplD_';NM=sys.argv[3].split(',') if len(sys.argv)>3 else list(D);b=np.load(PR+'base/g.npz')
    for n in NM:
        f=PR+'%s/g.npz'%n
        if not os.path.exists(f): continue
        a=np.load(f);gA,gB=[(a[t]-b[t])/EPS for t in ('gA','gB')];r=np.zeros(S.N,complex)
        for k in range(K+1):
            for t,g in ((ti[0],gA),(ti[1],gB)):
                s=cl(k);e=g[10+k].copy()
                if t==ti[0]: e[M]=0
                o=S.o[s];r[S.off[k]+o[t]:S.off[k]+o[t+1]]=S.V[s][t].conj().T@e
        r[S.sl(0)]=r[S.sl(0)].real;y=solve((X.Pinv(r),0.));c=co(y);print('A E Gamma on %s: size %.3f ; on U %.3f on V %.3f off %.3f'%(n,nrm(y),c[0],c[1],nrm(off(y,c))),flush=True);np.savez('/tmp/dir_%s_T.npz'%n,z=y[0],om=y[1],gA=gA,gB=gB,c=c)

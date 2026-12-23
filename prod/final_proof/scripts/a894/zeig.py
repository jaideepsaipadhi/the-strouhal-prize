"""usage: zeig.py K DEG NIT : A = q(MB) M P with M = I + X (L^-1 - I) Y^+ (outlier eigen-deflation of B = P DF), 1 - t q(t) = p(t); then I - A DF = p(MB) exactly, for ANY X,Y,p.
Stages: right Arnoldi (B), left Arnoldi (G-adjoint of B), Arnoldi on MB -> p, power iterations for |p(MB)|_{H2} and |A|_{L2->H2}.  Every stage is on disk and resumable."""
import sys;from space import *
K,DEG,NIT=map(int,sys.argv[1:4]);NA=36;log=lambda *a:print(*a,flush=True)
z=np.load(OUT+'/orbit_K%d.npz'%K);gc.set_phase_ref(SPEC%K,orbit(K)[0]);X_=Ctx(K,z['c'],float(z['Om']),refine=1);S=X_.S;RG=RGram(S,X_.G);N=int(S.N)+1;log('ctx ready')
ga=lambda x:np.concatenate([RG.app(x[:-1]),x[-1:]]);gs=lambda x:np.concatenate([RG.solve(x[:-1]),x[-1:]]);nr=lambda x:np.sqrt((ga(x)@x.conj()).real);ip=lambda Q,x:(np.conj(x)@np.asarray(Q).T).real
def B(x): y,p=X_.J(x[:-1],x[-1].real);return np.concatenate([X_.Pinv(y),[p]])
def BT(w): y,p=S.JT(X_.x,X_.PinvH(w[:-1]),w[-1].real);return np.concatenate([y,[p]])
Bs=lambda x:gs(BT(ga(x)))
def rnd(sd):
    g=np.random.default_rng(sd);v=g.standard_normal(N)+1j*g.standard_normal(N);v[-1]=.1
    for k in range(K+1): d,lu=RG.lu[cl(k)];v[S.sl(k)]=d*lu.solve(v[S.sl(k)])/(1+k)
    v[S.sl(0)]=v[S.sl(0)].real;return v/nr(v)
def arn(op,v,m,tag,stop=0.):
    f='%s/zv_%s_K%d.bin'%(OUT,tag,K);h='%s/zv_%s_K%d.npz'%(OUT,tag,K);Q=np.memmap(f,complex,'r+' if os.path.exists(f) else 'w+',shape=(m+1,N));H=np.zeros((m+1,m));j0=0
    if os.path.exists(h): q=np.load(h);j0=int(q['j']);H=q['H']
    else: Q[0]=v
    t=time.time();e=np.zeros(m+1);e[0]=1
    for j in range(j0,m):
        w=op(np.array(Q[j]))
        for _ in range(2): c=ip(Q[:j+1],ga(w));H[:j+1,j]+=c;w=w-c@np.asarray(Q[:j+1])
        H[j+1,j]=nr(w);Q[j+1]=w/H[j+1,j];Q.flush();np.savez(h+'.t.npz',H=H,j=j+1);os.replace(h+'.t.npz',h)
        r=np.linalg.norm(H[:j+2,:j+1]@np.linalg.lstsq(H[:j+2,:j+1],e[:j+2],rcond=None)[0]-e[:j+2])
        if j%6==5: log('  %s %d res %.2e %.0fs'%(tag,j+1,r,time.time()-t))
    return Q,H
def outl(Q,H,m,tol=.9):
    w,Y=np.linalg.eig(H[:m,:m]);res=abs(H[m,m-1]*Y[-1]);I=[i for i in range(m) if abs(1-w[i])>tol and res[i]<1e-3 and w[i].imag>=-1e-12]
    log('  eig (|1-l|>%.2f): '%tol+' '.join('%.3f%+.3fi[%.0e]'%(w[i].real,w[i].imag,res[i]) for i in np.argsort(-abs(1-w))[:20]));return {complex(w[i]):Y[:,i] for i in I}
Qr,Hr=arn(B,rnd(1),NA,'R');Ql,Hl=arn(Bs,rnd(2),NA,'L');er,el=outl(Qr,Hr,NA),outl(Ql,Hl,NA)
X=[];Y=[]
for w,y in er.items():
    v=min(el,key=lambda q:abs(q-w)) if el else None
    if v is None or abs(v-w)>1e-2: continue
    a=[y.real,y.imag] if abs(w.imag)>1e-9 else [(y/y[np.argmax(abs(y))]).real];b=el[v];b=[b.real,b.imag] if abs(w.imag)>1e-9 else [(b/b[np.argmax(abs(b))]).real]
    X+=[q@np.asarray(Qr[:NA]) for q in a];Y+=[ga(q@np.asarray(Ql[:NA])) for q in b]           # Y are Euclidean covectors
assert X,'no matched outliers'
X,Y=np.array(X),np.array(Y);X=np.linalg.solve(np.linalg.cholesky(np.array([ip(X,ga(x)) for x in X])),X);YX=np.array([ip(X,y) for y in Y]);BX=np.array([B(x) for x in X]);L=np.linalg.solve(YX,np.array([ip(BX,y) for y in Y]))
Wd=(np.linalg.inv(L)-np.eye(len(X)))@np.linalg.inv(YX);log('deflated %d; cond Y*X %.1e  invariance |BX-XL| %.1e  eig '%(len(X),np.linalg.cond(YX/np.linalg.norm(YX,axis=1)[:,None]),np.linalg.norm(BX-L.T@X)/np.linalg.norm(BX)),np.round(np.linalg.eigvals(L),3))
M=lambda x:x+(Wd@ip(Y,x))@X
MT=lambda w:w+(Wd.T@ip(X,w))@Y
D=lambda x:M(B(x));DT=lambda w:BT(MT(w))
QD,HD=arn(D,rnd(4),DEG,'D%d'%len(X))
def roots(H,m):
    H=H[:m+1,:m];Hm=H[:m];e=np.zeros(m);e[-1]=1;th=[t for t in np.linalg.eigvals(Hm+H[m,m-1]**2*np.outer(np.linalg.solve(Hm.T,e),e)) if t.imag>=0]
    Lg=lambda t:sum(np.log(abs(1-t/a)+1e-300)+(np.log(abs(1-t/np.conj(a))+1e-300) if abs(a.imag)>1e-10 else 0) for a in out);th.sort(key=lambda t:-abs(t));out=[th.pop(0)]
    while th: i=int(np.argmax([Lg(t)+np.log(abs(t)) for t in th]));out.append(th.pop(i))
    return out
F=[((1/t).real,0.) if abs(t.imag)<1e-10 else (2*(1/t).real,-abs(1/t)**2) for t in roots(HD,DEG)]
def run(y,op,FF,acc=False):
    s=y;A=np.zeros_like(y);h=[]
    for a,b in FF:
        w=op(s);n=s-a*w
        if acc: A=A+a*s
        if b: 
            n=n-b*op(w)
            if acc: A=A+b*w
        s=n;h.append(np.linalg.norm(s))
    return (s,A) if acc else (s,h)
np.savez(OUT+'/zeig_K%d.npz'%K,X=X,Y=Y,Wd=Wd,F=np.array(F),HD=HD)
v=rnd(5)
for it in range(0 if os.environ.get('ONLYA') else NIT):
    t=time.time();y,h=run(v,D,F);log('Z0 it %d  |p(MB)v|_H2 = %.4e   path %s  %.0fs'%(it,nr(y),' '.join('%.0e'%(x/np.linalg.norm(v)) for x in h[::3]),time.time()-t));w,_=run(ga(y),DT,F[::-1]);v=gs(w);v/=nr(v);np.savez(OUT+'/zworst_K%d.npz'%K,v=v)
def prof(u,A):
    """where the forcing f = (Stokes) u and the response A f live: shares per radial shell, and per harmonic"""
    C=S.C;rq,wq=np.asarray(C.rq),np.asarray(C.wq);ed=[.5,1,2,4,8,16,24,32,40,48.01];nb=len(ed)-1;b=np.digitize(rq,ed)-1;ms=np.arange(-S.M,S.M+1)[:,None];Ff=np.zeros((K+1,nb));Uu=np.zeros((K+1,nb));Hh=np.zeros((K+1,nb))
    ks=range(6);cu,ca=S.coef(u),S.coef(A[:-1]);W=2*np.pi*wq*rq
    for a in range(0,len(rq),16):
        q=slice(a,a+16);r=rq[q];Ar,At=C.test_fields(r);E0,E1,E2=[np.asarray(C.basis.eval(r,d)) for d in range(3)]
        for k in ks:
            c=cu[K+k];d=(abs(np.einsum('mrj,mj->mr',Ar,c))**2+abs(np.einsum('mrj,mj->mr',At,c))**2).sum(0)*W[q]*(2 if k else 1);c=ca[K+k];p0,p1,p2=c@E0.T,c@E1.T,c@E2.T
            e=(abs(ms*p0/r)**2+abs(p1)**2).sum(0)*W[q]*(2 if k else 1);g=(abs(p2+p1/r-ms**2*p0/r**2)**2).sum(0)*W[q]*(2 if k else 1)
            for i in range(len(r)): Ff[k,b[a+i]]+=d[i];Uu[k,b[a+i]]+=e[i];Hh[k,b[a+i]]+=g[i]
    for nm,T in (('forcing |f|^2',Ff),('response |u|^2 (L2)',Uu),('response |vort|^2',Hh)):
        log('  %s total %.3e | shells %s: %s | k: %s'%(nm,T.sum(),ed,' '.join('%.3f'%x for x in T.sum(0)/T.sum()),' '.join('%.3f'%x for x in T.sum(1)[:6]/T.sum())))
    np.savez(OUT+'/worstA_K%d%s.npz'%(K,os.environ.get('RMAX','')),u=u,A=A,Ff=Ff,Uu=Uu,Hh=Hh)
RS=RGram(S,X_.GS);mask=np.ones(S.N)
for k in range(K+1):
    o=S.o[cl(k)]
    for q in S.C.basis.trace_idx[:2]: mask[S.off[k]+o[q]:S.off[k]+o[q+1]]=0
RM=float(os.environ.get('RMAX','99'));el=S.C.basis.elems;sup=PC._sup(type('Q',(),dict(C=S.C,n=S.n))());cutd=[j for j in range(S.n) if sup[j] and max(el[e][1] for e in sup[j])>RM]
for k in range(K+1):
    o=S.o[cl(k)]
    for q in cutd: mask[S.off[k]+o[q]:S.off[k]+o[q+1]]=0
log('forcing restricted to r < %.1f: %d of %d radial dofs dropped'%(RM,len(cutd),S.n));u=mask*rnd(6)[:-1];wt=np.repeat([1.]+[2.]*K,S.dims)
for it in range(NIT):
    t=time.time();u=u/np.sqrt(np.vdot(u,RS.app(u)).real);f=mask*RS.app(u)/wt;_,A=run(M(np.concatenate([X_.Pinv(f),[0]])),D,F,True);Gy=ga(A);n=np.sqrt((Gy@A.conj()).real)
    prof(u,A)
    log('|A|_{L2->H2} it %d  %.4e  k-share %s  %.0fs'%(it,n,' '.join('%.2f'%np.sqrt((Gy[S.sl(k)]@A[S.sl(k)].conj()).real/n**2) for k in range(6)),time.time()-t))
    _,A=run(Gy,DT,F,True);u=mask*X_.PinvH(MT(A)[:-1])/wt
log('ALLDONE')

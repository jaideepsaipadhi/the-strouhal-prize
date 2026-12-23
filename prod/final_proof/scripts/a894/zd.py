"""usage: zeig.py K DEG NIT : A = q(MB) M P with M = I + X (L^-1 - I) Y^+ (outlier eigen-deflation of B = P DF), 1 - t q(t) = p(t); then I - A DF = p(MB) exactly, for ANY X,Y,p.
Stages: right Arnoldi (B), left Arnoldi (G-adjoint of B), Arnoldi on MB -> p, power iterations for |p(MB)|_{H2} and |A|_{L2->H2}.  Every stage is on disk and resumable."""
import sys;from space import *
K,DEG,NIT=map(int,sys.argv[1:4]);NA=30;log=lambda *a:print(*a,flush=True)
z=np.load(OUT+'/orbit_K%d.npz'%K);gc.set_phase_ref(SPEC%K,orbit(K)[0]);X_=Ctx(K,z['c'],float(z['Om']),refine=1);S=X_.S;X_.G=X_.G1+S.gram('W');RG=RGram(S,X_.G);N=int(S.N)+1;log('ctx ready')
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

P2=np.repeat([1.]+[2.]*K,S.dims);GS_=X_.GS;am_=np.abs(np.arange(-S.M,S.M+1));t0_,t1_=S.C.basis.trace_idx[:2]
def TW(w):
    """test field of w: closure rows (ti0 for m!=0, ti1) are not L2 pairings and drop out; the m=0 flux row (ti0, m=0) IS a Galerkin row and stays"""
    c=[]
    for k in range(K+1): X=S.mul(S.V,cl(k),w[S.sl(k)]);v=X[S.M,t0_];X[:,t0_]=0;X[S.M,t0_]=v;X[:,t1_]=0;c.append(X)
    return c
def Sapp(w):
    """rows of f = A TW(w):  <f, A phi>, on the same rows"""
    o=np.empty(S.N,complex)
    for k,X in enumerate(TW(w)): Y=np.einsum('mij,mj->mi',GS_[am_],X,optimize=True);v=Y[S.M,t0_];Y[:,t0_]=0;Y[S.M,t0_]=v;Y[:,t1_]=0;o[S.sl(k)]=S.mulH(S.V,cl(k),Y)
    return o
fn=lambda w:np.sqrt((np.vdot(w,Sapp(w)*P2)).real)                 # |f|_L2 (+-k both counted)
Gp=[G_ for G_ in (S.gram('L2'),S.gram('H1')-S.gram('L2'),S.gram('W'))]
def comp(A):
    """per harmonic (one-sided) a_k=|u|, b_k=|grad u|, c_k=|Lap u| (each two-sided harmonic counted singly)"""
    o=np.zeros((3,K+1))
    for i,g in enumerate(Gp):
        Y=S.gapply(g,A[:-1])
        for k in range(K+1): o[i,k]=np.sqrt(max((Y[S.sl(k)]@A[:-1][S.sl(k)].conj()).real/(2 if k else 1),0))
    return o
_rq,_wq=np.asarray(S.C.rq),np.asarray(S.C.wq);_TF=None
def shell(w,k):
    c=TW(w)[k];ed=[1,1.5,2,4,8,16,24,32,40,45,48.01];o=np.zeros(len(ed)-1);am=np.zeros(353)
    for a in range(0,len(_rq),16):
        r=_rq[a:a+16]
        Ar,At=S.C.test_fields(r);q=(abs(np.einsum('mrj,mj->mr',Ar,c))**2+abs(np.einsum('mrj,mj->mr',At,c))**2)*2*np.pi*r*_wq[a:a+16];am+=q.sum(1)
        for i in range(len(r)):
            j=np.searchsorted(ed,r[i])-1
            if 0<=j<len(o): o[j]+=q[:,i].sum()
    mm=abs(np.arange(-176,177));log('   forcing shells',' '.join('%g-%g:%.3f'%(u,v,x/o.sum()) for u,v,x in zip(ed,ed[1:],o)),'| m',' '.join('%d:%.3f'%(m,am[mm==m].sum()/am.sum()) for m in (0,1,2,3,4,5,6,8,10)))
Sip=lambda a,b:np.vdot(a,Sapp(b)*P2).real
def fwd(w): return run(M(np.concatenate([X_.Pinv(Sapp(w)),[0]])),D,F,True)[1]
def adj(A): return X_.PinvH(MT(run(ga(A),DT,F,True)[1])[:-1])/P2
two=np.array([1.]+[2.]*K);f2=OUT+'/mode_K%d.npz'%K
def rep(tag,A,t):
    c=comp(A);log('%s |A f| %.4e  comps(l2) u %.3e grad %.3e lap %.3e  dOm %.2e | l1: u %.3e grad %.3e lap %.3e | %.0fs'%(tag,nr(A),*[np.sqrt((c[i]**2*two).sum()) for i in range(3)],A[-1],*[(c[i]*two).sum() for i in range(3)],time.time()-t))
if os.path.exists(f2): q=np.load(f2);w1,U1=q['w'],q['U']
else:
    w=np.load(OUT+'/zcw_K%d_1.npz'%K)['A'];w=adj(w);w=w/fn(w)                       # start: adjoint of the known mode, all harmonics
    for it in range(2): t=time.time();U1=fwd(w);rep('mode 1 it %d'%it,U1,t);w1=w;w=adj(U1);w=w/fn(w)
    w1=w;U1=fwd(w1);np.savez(f2,w=w1,U=U1);log('harmonic shares of w: '+' '.join('%.3f'%fn(np.where(np.arange(S.N)//1*0+np.repeat(np.arange(K+1),S.dims)==k,w1,0)) for k in range(6)));shell(w1,1)
u=rnd(77)[:-1];z=lambda u:u-Sip(w1,u)*w1
for it in range(4):
    t=time.time();u=z(u);u=u/fn(u);A=fwd(u);rep('mode 2 it %d'%it,A,t);np.savez(OUT+'/mode2_K%d.npz'%K,u=u,A=A);u=adj(A)
log('ALLDONE')

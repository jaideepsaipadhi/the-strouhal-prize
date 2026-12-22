"""usage: zdef.py K r j nit : A = sum_{i<j} R^i M P,  M=(I-E_r)^{-1}, E_r = top-r singular part of E=I-P DF (from gkl.py), R = M(E-E_r); then I - A DF = R^j exactly.
Prints power-iteration lower estimates of Z0=|R^j|_{H2} and |A|_{L2->H2} (dual = Stokes pairing, trace rows excluded)."""
import sys;from space import *
K,r,J_,NIT=map(int,sys.argv[1:5]);what=sys.argv[5] if len(sys.argv)>5 else 'ZA';log=lambda *a:print(*a,flush=True)
z=np.load(OUT+'/orbit_K%d.npz'%K);gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,z['c'],float(z['Om']),refine=1);S=X.S;RG=RGram(S,X.G);RS=RGram(S,X.GS);N=S.N+1
q=np.load(OUT+'/gkl_K%d.npz'%K);A,Bt=q['A'],q['Bt'];m=len(A);u_,s_,vh=np.linalg.svd(np.diag(A)+np.diag(Bt[:-1],1));r=min(r,m)
def ld(nm): f='%s/gkl_%s_K%d.npy'%(OUT,nm,K);return np.memmap(f,complex,'r',offset=os.path.getsize(f)-200*int(N)*16,shape=(200,int(N)))
Ur=u_[:,:r].T@np.asarray(ld('U')[:m]);Vr=vh[:r]@np.asarray(ld('V')[:m]);sg=s_[:r]
ga=lambda x:np.concatenate([RG.app(x[:-1]),x[-1:]]);gs=lambda x:np.concatenate([RG.solve(x[:-1]),x[-1:]])
GU=np.array([ga(x) for x in Ur]);GV=np.array([ga(x) for x in Vr]);ip=lambda Q,x:(Q.conj()@x).real
C=np.linalg.inv(np.diag(1/sg)-ip(GV,Ur.T));log('ctx ready: m %d r %d sigma_r %.3f |U*U-1| %.1e  |M| on span %.2e'%(m,r,sg[-1],np.linalg.norm(ip(GU,Ur.T)-np.eye(r)),np.linalg.norm(np.eye(r)+ip(GU,Ur.T)@C@ip(GV,Ur.T),2)))
log('sigma',' '.join('%.3g'%x for x in s_[:60]))
def E(x): y,p=X.J(x[:-1],x[-1].real);o=x.copy();o[:-1]-=X.Pinv(y);o[-1]-=p;return o
def ET(w): y,p=S.JT(X.x,X.PinvH(w[:-1]),w[-1].real);o=w.copy();o[:-1]-=y;o[-1]-=p;return o
M_=lambda x:x+(C@ip(GV,x))@Ur
MT=lambda w:w+(C.T@ip(Ur,w))@GV
R=lambda x:M_(E(x)-(sg*ip(GV,x))@Ur)
def RT(w): w=MT(w);return ET(w)-(sg*ip(Ur,w))@GV
nr=lambda x:np.sqrt((ga(x)@x.conj()).real)
def rnd(sd):
    g=np.random.default_rng(sd);v=g.standard_normal(N)+1j*g.standard_normal(N);v[-1]=.1
    for k in range(K+1): d,lu=RG.lu[cl(k)];v[S.sl(k)]=d*lu.solve(v[S.sl(k)])/(1+k)
    v[S.sl(0)]=v[S.sl(0)].real;return v/nr(v)
if 'Z' in what:
    v=rnd(5)
    for it in range(NIT):
        t=time.time();y=v;h=[]
        for _ in range(J_): y=R(y);h.append(nr(y))
        log('Z0 it %d  |R^i v|: %s   %.0fs'%(it,' '.join('%.3g'%x for x in h),time.time()-t))
        w=ga(y)
        for _ in range(J_): w=RT(w)
        v=gs(w);v/=nr(v);np.savez(OUT+'/zv_K%d.npz'%K,v=v)
if 'A' in what:
    mask=np.ones(S.N);t0=S.C.basis.trace_idx
    for k in range(K+1):
        o=S.o[cl(k)]
        for t in t0[:2]: mask[S.off[k]+o[t]:S.off[k]+o[t+1]]=0
    g=np.random.default_rng(3);u=mask*(g.standard_normal(S.N)+1j*g.standard_normal(S.N))
    for k in range(K+1): d,lu=RG.lu[cl(k)];u[S.sl(k)]=d*lu.solve(u[S.sl(k)])/(1+k)
    u*=mask;u[S.sl(0)]=u[S.sl(0)].real;wt=np.repeat([1.]+[2.]*K,S.dims)
    for it in range(NIT):
        t=time.time();u/=np.sqrt(np.vdot(u,RS.app(u)).real)          # f = L2 field A u, |f|=|u|_S ; rows r = S u / weight
        f=mask*RS.app(u)/wt;s=M_(np.concatenate([X.Pinv(f),[0]]));acc=s.copy()
        for _ in range(J_-1): s=R(s);acc=acc+s
        Gy=ga(acc);n=np.sqrt((Gy@acc.conj()).real);pk=[np.sqrt((Gy[S.sl(k)]@acc[S.sl(k)].conj()).real)/n for k in range(6)]
        log('|A|_{L2->H2} it %d  %.4e  last/sum %.1e  k-share %s  %.0fs'%(it,n,nr(s)/n,' '.join('%.2f'%x for x in pk),time.time()-t))
        s=Gy;acc=s.copy()
        for _ in range(J_-1): s=RT(s);acc=acc+s
        u=mask*X.PinvH(MT(acc)[:-1])/wt
log('ALLDONE')

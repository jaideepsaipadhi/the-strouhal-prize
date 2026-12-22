"""usage: z0.py K deg nround : Z0 = |I - A DF|_{H2} and |A|_{L2->H2} for the fixed linear A = q(B)P, B = P DF (bordered by phase/Omega), 1 - t q(t) = p(t) = prod(1 - t/th_i).
Round 0: th = harmonic Ritz values from Arnoldi on a random H2 vector.  Then power iteration on p(B)*p(B); if the norm exceeds .5 the th are recomputed from the worst vector.  Checkpointed."""
import sys;from space import *
K,DEG,NR=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]);log=lambda *a:print(*a,flush=True)
z=np.load(sorted([f for f in (OUT+'/orbit_K%d.npz'%K,OUT+'/orbit_K20.npz') if os.path.exists(f)],key=lambda f:'K%d'%K not in f)[0]);c,Om=padK(z['c'],K),float(z['Om']);gc.set_phase_ref(SPEC%K,orbit(K)[0])
X=Ctx(K,c,Om,refine=1);S=X.S;RG=RGram(S,X.G);log('ctx ready')
add=lambda a,b,s:(a[0]+s*b[0],a[1]+s*b[1])
nrm=lambda a:np.sqrt(np.vdot(a[0],RG.app(a[0])).real+a[1]**2)
sc=lambda a,s:(a[0]*s,a[1]*s)
def B(u): y,q=X.J(u[0],u[1]);return X.Pinv(y),q
def BT(w):                                                        # Euclidean transpose of B
    return S.JT(X.x,X.PinvH(w[0]),w[1])
def rnd(seed):
    r=np.random.default_rng(seed);z=r.standard_normal(S.N)+1j*r.standard_normal(S.N);z[S.sl(0)]=z[S.sl(0)].real
    for k in range(K+1):                                         # white noise in the H2 inner product, damped in k
        d,lu=RG.lu[cl(k)];z[S.sl(k)]=d*lu.solve(z[S.sl(k)])/(1+k)
    z[S.sl(0)]=z[S.sl(0)].real;u=(z,.1);return sc(u,1/nrm(u))
def arnoldi(b,m,tag):
    f='%s/arn_%s_K%d.npz'%(OUT,tag,K)
    if os.path.exists(f) and np.load(f)['H'].shape[1]>=m: return np.load(f)['H']
    Q=[sc(b,1/nrm(b))];GQ=[(RG.app(Q[0][0]),Q[0][1])];H=np.zeros((m+1,m));t=time.time()
    for j in range(m):
        w=B(Q[j])
        for _ in range(2):
            for i in range(j+1): h=np.vdot(w[0],GQ[i][0]).real+w[1]*GQ[i][1];H[i,j]+=h;w=add(w,Q[i],-h)
        H[j+1,j]=nrm(w);w=sc(w,1/H[j+1,j]);Q.append(w);GQ.append((RG.app(w[0]),w[1]));e=np.zeros(j+2);e[0]=1
        r=np.linalg.norm(H[:j+2,:j+1]@np.linalg.lstsq(H[:j+2,:j+1],e,rcond=None)[0]-e)
        if j%5==4: log('  arn %s %d res %.2e  %.0fs'%(tag,j+1,r,time.time()-t));np.savez(f+'.t.npz',H=H[:j+2,:j+1]);os.replace(f+'.t.npz',f)
        if r<1e-7: break
    return H[:j+2,:j+1]
def roots(H,m):
    H=H[:m+1,:m];Hm=H[:m];e=np.zeros(m);e[-1]=1;th=np.linalg.eigvals(Hm+H[m,m-1]**2*np.outer(np.linalg.solve(Hm.T,e),e))   # harmonic Ritz values
    th=[t for t in th if t.imag>=0];out=[];L=lambda t:sum(np.log(abs(1-t/a)+1e-300)+np.log(abs(1-t/np.conj(a))+1e-300) for a in out)   # Leja order
    th.sort(key=lambda t:-abs(t));out=[th.pop(0)]
    while th: i=int(np.argmax([L(t)+np.log(abs(t)) for t in th]));out.append(th.pop(i))
    return out
def factors(th):
    f=[]
    for t in th:
        if abs(t.imag)<1e-10*abs(t): f.append((1/t.real,0.))
        else: i=1/t;f.append((2*i.real,-abs(i)**2))
    return f                                                      # factor = I - a B - b B^2
def pB(u,F,BB):
    for a,b in F:
        w=BB(u);v=add(u,w,-a)
        if b: v=add(v,BB(w),-b)
        u=v
    return u
def AP(y,F,T=False):
    """q(B) y with 1 - t q(t) = p(t):  s <- y; acc += (a + b B) s; s <- factor s.  T: the Euclidean transpose q(B)^T"""
    BB=BT if T else B;acc=(np.zeros_like(y[0]),0.);s=y
    for a,b in F:
        w=BB(s);acc=add(acc,s,a);n=add(s,w,-a)
        if b: acc=add(acc,w,b);n=add(n,BB(w),-b)
        s=n
    return acc,s
def star(w):                                                      # G^{-1} of a Euclidean covector
    return RG.solve(w[0]),w[1]
if __name__=='__main__':
    v=rnd(1);tag='r0'
    for rd in range(NR):
        H=arnoldi(v,DEG,tag);F=factors(roots(H,H.shape[1]));log('round %d: deg %d, |th| min %.2e max %.2e'%(rd,H.shape[1],min(abs(np.linalg.eigvals(H[:-1]))),max(abs(np.linalg.eigvals(H[:-1])))))
        np.savez('%s/poly_K%d.npz'%(OUT,K),F=np.array(F));g=rnd(100+rd);best=0
        for it in range(3):
            t=time.time();y=pB(g,F,B);n=nrm(y);log('  |p(B)| >= %.4e  (it %d, %.0fs)'%(n,it,time.time()-t))
            np.savez('%s/worst_K%d.npz'%(OUT,K),z=g[0],om=g[1],n=n)
            if n>.5 and it>=1: break
            w=star(pB((RG.app(y[0]),y[1]),F[::-1],BT));g=sc(w,1/nrm(w))
        if n<=.5: break
        v=g;tag='r%d'%(rd+1)
    log('ALLDONE')

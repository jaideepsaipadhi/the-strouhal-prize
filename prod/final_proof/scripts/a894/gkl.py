"""usage: gkl.py K m : Golub-Kahan-Lanczos for E = I - B, B = P DF (bordered by phase/Omega), in the H2 inner product; full reorthogonalisation, vectors on disk, resumable every step."""
import sys;from space import *
import numpy.lib.format as nf
K,MM=int(sys.argv[1]),int(sys.argv[2]);log=lambda *a:print(*a,flush=True)
z=np.load(OUT+'/orbit_K%d.npz'%K);gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,z['c'],float(z['Om']),refine=1);S=X.S;RG=RGram(S,X.G);log('ctx ready')
N=int(S.N)+1
def mm(nm,n):
    f='%s/gkl_%s_K%d.npy'%(OUT,nm,K);return np.memmap(f,complex,'r+',offset=os.path.getsize(f)-n*N*16,shape=(n,N)) if os.path.exists(f) else nf.open_memmap(f,'w+',complex,(n,N))
U,V=mm('U',200),mm('V',200);fs='%s/gkl_K%d.npz'%(OUT,K)
ga=lambda x:np.concatenate([RG.app(x[:-1]),x[-1:]]);gs=lambda x:np.concatenate([RG.solve(x[:-1]),x[-1:]])
def E(x): y,q=X.J(x[:-1],x[-1].real);r=x.copy();r[:-1]-=X.Pinv(y);r[-1]-=q;return r
def ET(w): y,q=S.JT(X.x,X.PinvH(w[:-1]),w[-1].real);r=w.copy();r[:-1]-=y;r[-1]-=q;return r
def orth(w,Q,j):
    for _ in range(2):
        g=ga(w).conj()
        if j: w=w-(np.asarray(Q[:j])@g).real@np.asarray(Q[:j])
    n=np.sqrt((ga(w)@w.conj()).real);return w/n,n
if os.path.exists(fs): q=np.load(fs);A,Bt,j0=list(q['A']),list(q['Bt']),len(q['A'])
else:
    r=np.random.default_rng(1);v=r.standard_normal(N)+1j*r.standard_normal(N);v[-1]=.1
    for k in range(K+1): d,lu=RG.lu[cl(k)];v[S.sl(k)]=d*lu.solve(v[S.sl(k)])/(1+k)
    v[S.sl(0)]=v[S.sl(0)].real;V[0]=orth(v,V,0)[0];A,Bt,j0=[],[],0
t=time.time()
for j in range(j0,MM):
    u=E(np.array(V[j]))
    if j: u=u-Bt[j-1]*U[j-1]
    U[j],a=orth(u,U,j);v=gs(ET(ga(np.array(U[j]))))-a*V[j];V[j+1],b=orth(v,V,j+1);A.append(a);Bt.append(b);U.flush();V.flush();np.savez(fs+'.t.npz',A=A,Bt=Bt);os.replace(fs+'.t.npz',fs)
    if j%4==3 or j<2: s=np.linalg.svd(np.diag(A)+np.diag(Bt[:-1],1),compute_uv=0);log('%d %.0fs  sigma'%(j+1,time.time()-t),' '.join('%.3g'%x for x in s[:40]))
log('ALLDONE')

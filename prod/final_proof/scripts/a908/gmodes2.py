"""908: modes of the whole-exterior form on the COMPLETE test space, i.e. including net swirl (psi = c_k(t) on the cylinder, odd k, m = 0; multiplier corrected at the wall as in swirlj.py), after the functionals of the 28 modes found without swirl have been added:
   Q1 = Q + sum beta_i e_i e_i^T ,   Q1 z = lam V z .  The modes with lam < LMAX give the extra functionals that are needed.
 usage: gmodes2.py KH nxi hs SHIFT TAGOLD TAGNEW LMAX NSTEP      env as gform.py (same grid as TAGOLD); TAGOLD = none: no functionals added"""
import sys;TAGO,TAGN,LMAX,NS=sys.argv[5],sys.argv[6],float(sys.argv[7]),int(sys.argv[8]);sys.argv=sys.argv[:5]
exec(open('gform.py').read().split("if __name__=='__main__':")[0])
from scipy.linalg.blas import dsbmv
exec(open('swirlj.py').read())
neg,mn,pos,fac,tt=eliminate(True);log('shift %g: negative pivots %d  (%.0fs)'%(eta,neg.sum(),tt));B,Qcc,gs,gc_=border()
Ys=np.array([solve(fac,B[:,q].copy()).ravel() for q in range(nc)]).T;Sc=Qcc-B.T@Ys;Sc=.5*(Sc+Sc.T);log('swirl block at the shift: eigenvalues '+' '.join('%.3f'%v for v in np.linalg.eigvalsh(Sc)));Si=np.linalg.inv(Sc)
VM=vmats();shp=(G.NR,nx,H)
# extended vectors: full coefficient arrays whose rows 0,1 equal c_a (odd a) or 0; functionals: arrays with rows 0,1 used only through their sum (stored in row 0, column 0)
def Vx(x):
    o=np.zeros(shp)
    for a in range(H): kl,K_,M_=VM[hk[a]%2];o[:,:,a]=dsbmv(kl,2.,np.asfortranarray(K_),x[:,:,a].ravel(),lower=1).reshape(G.NR,nx)
    s=o[:2].sum((0,1));o[:2]=0;o[-2:]=0
    for a in od: o[0,0,a]=s[a]
    return o
def solve0(b):
    bc_=np.array([b[0,0,a] for a in od]);bi=b.copy();bi[:2]=0;y=solve(fac,bi).ravel();c=Si@(bc_-B.T@y);x=(y-Ys@c).reshape(shp);x[:2]=0
    for q,a in enumerate(od): x[:2,:,a]=c[q]
    return x
dot=lambda f,x:float((f[2:-2]*x[2:-2]).sum()+sum(f[0,0,a]*x[0,0,a] for a in od))
if TAGO!='none':
    from gmode import Modes
    Md=Modes(TAGO);be=np.maximum(.3-Md.lam,0);U=[]
    for i in range(Md.n):                                                     # functionals by quadrature (works on any grid)
        u=np.zeros(shp)
        for k in range(min(KH,Md.KH)+1):
            w=G.adj(k,0*G.dA,0*G.dA,nu*Md.om(i,k,G.r[:,0],xi=G.xi)*G.dA*2)
            if k==0: u[:,:,0]=w.real
            else: u[:,:,2*k-1]=2**.5*w.real;u[:,:,2*k]=-2**.5*w.imag
        t=u[:2].sum((0,1));u[:2]=0;u[-2:]=0
        for a in od: u[0,0,a]=t[a]
        U.append(u)
    WU=[solve0(u) for u in U];Mi=np.linalg.inv(np.diag(1/be)+np.array([[dot(u,w) for w in WU] for u in U]));log('update rank %d'%len(U))
def slv(b):
    x=solve0(b)
    if TAGO!='none': x=x-np.tensordot(Mi@np.array([dot(b,w) for w in WU]),np.array(WU),1)
    return x
rng=np.random.default_rng(1);q=rng.normal(size=shp);q[:2]=0;q[-2:]=0
for a in od: q[:2,:,a]=rng.normal()
q=slv(Vx(q));Vq=Vx(q);n_=dot(Vq,q)**.5;Qs=[q/n_];Vs=[Vq/n_];al,bt=[],[];t0=time.time()
for j in range(NS):
    w=slv(Vs[-1]);al.append(dot(Vs[-1],w))
    for _ in range(2):
        c=[dot(v,w) for v in Vs]
        for ci,qi in zip(c,Qs): w-=ci*qi
    Vw=Vx(w);n_=dot(Vw,w)**.5;bt.append(n_);Qs.append(w/n_);Vs.append(Vw/n_)
    if j%20==19 or j==NS-1:
        th,Z=sl.eigh_tridiagonal(al,bt[:-1]);lam=eta+1/th;res=abs(bt[-1]*Z[-1])/th;I=[i for i in np.argsort(lam) if 0<th[i] and lam[i]<LMAX+.15];NB=[i for i in range(len(th)) if th[i]<0 and res[i]>-1e-1*abs(1) and abs(bt[-1]*Z[-1][i])<.05*abs(th[i])];log('   below the shift: '+' '.join('%.2f'%lam[i] for i in NB)) if NB else 0;log('step %d: '%(j+1)+' '.join('%.2f(%.0e)'%(lam[i],res[i]) for i in I[:44])+' (%.0fs)'%(time.time()-t0))
I=NB+[i for i in I if lam[i]<LMAX];F=np.array([sum(Z[j,i]*Qs[j] for j in range(NS)) for i in I]);np.savez('/tmp/w908/gmodes_%s.npz'%TAGN,lam=lam[I],res=res[I],c=F,rk=rk,nxi=nxi,PD=PD,KH=KH,c0=2.8,Om=Om,C0=C0,DEL=DEL)
gr=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(G.NR)]))
for i,f in zip(I,F):
    d=np.maximum(f*Vx(f),0).sum(1);p=d.sum(1);print('lam %.2f : centre r=%.1f ; harmonics '%(lam[i],np.exp((p*np.log(gr)).sum()/p.sum()))+' '.join('%.2f'%d[:,hk==k].sum() for k in range(KH+1))+' ; swirl '+' '.join('%.2f'%f[0,0,a] for a in od))
log('ALLDONE')

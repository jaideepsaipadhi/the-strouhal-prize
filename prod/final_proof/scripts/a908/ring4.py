"""908: interface part of |F(ubar)|_{Z'}, measured properly.  A test field with trace (value a, slope b) at r=48: outside, the solver's own Galerkin rows give the reaction exactly (it depends only on the trace);
 inside, wide smooth lifts (width min(10, 4*48/|m|)).  Dual norm of the trace functional in the radial H-metric.   usage: ring4.py ORBIT OUTERTAG    env g6 + RMAX PD NQ"""
import sys;sys.path.insert(0,'.')
exec(open('ring.py').read().split("b=np.load('/tmp/w908/base_")[0])
import osg2,base2
G,cc=base2.load2(sys.argv[2]);G.setbase(cc);u,v,w_=list(G.U),list(G.V),G.W;u[0]=u[0]-np.cos(G.th);v[0]=v[0]+np.sin(G.th);ro=G.rows(u,v,w_,G.conv(u,v,w_,1));th,_=G.bset();P1=float(G.Bend[1][1])/48.;MM=130
KU=min(KO,G.K);rout=np.zeros((2,KU+1,2*MM+1),complex);mm_=np.arange(-MM,MM+1)
for k in range(KU+1):
    r=G.get(ro,k);A=np.array([G.proj_xi(k,(np.sin if k%2==0 else np.cos)(q*th)) for q in range(MM+1)])          # xi-coefficients of sin/cos m th (real)
    tr0=G.geo(np.array([np.log(48.)]),G.xi)[4][0];Ad=np.array([G.proj_xi(k,tr0/48.*q*(np.cos(q*th) if k%2==0 else -np.sin(q*th))) for q in range(MM+1)])     # value a(th) held at fixed xi has slope -th_rho a'(th)/R at fixed th: compensate
    f1=(A@r[1])/P1*2;f0=(A@(r[0]+r[1]))*2+(Ad@r[1])/P1*2                                                                   # both half planes ; tested with sin or cos m th
    for q in range(MM+1):
        # conj(e^{im th}) = cos - i sin ; the odd/even part of the functional vanishes by symmetry
        for s in ((q,-q) if q else (0,)): z=(-1j*np.sign(s) if k%2==0 else 1.);rout[0,k,MM+s]=z*f0[q];rout[1,k,MM+s]=z*f1[q]
def rows(f,r,w,L):
    ur,ut,z=f;p1,p2=gf.product(z,ut,KO,M,real=True),gf.product(z,ur,KO,M,real=True);kv=1j*np.arange(-KO,KO+1)[:,None,None];Fr,Ft=Om*kv*ur-p1,Om*kv*ut+p2;q=m[None,:,None];W=2*np.pi*r*w;return np.array([((Fr*np.conj(1j*q)*l0/r-Ft*l1-nu*z*(l2+l1/r-q**2*l0/r**2))*W).sum(2) for l0,l1,l2 in L])
rin=np.zeros((2,KU+1,2*MM+1),complex);gx,gw=np.polynomial.legendre.leggauss(10)
for a_,b_ in ((0,20),(20,40),(40,80),(80,MM+1)):
    wd=min(10.,4*48/max(b_,1));cel=np.linspace(0,1,9);x=(cel[:-1,None]+(gx+1)/16).ravel();w=np.tile(gw/16,8);L=[(1-10*x**3+15*x**4-6*x**5,-(-30*x**2+60*x**3-30*x**4)/wd,(-60*x+180*x**2-120*x**3)/wd**2),(-wd*(x-6*x**3+8*x**4-3*x**5),1-18*x**2+32*x**3-15*x**4,-(-36*x+96*x**2-60*x**3)/wd)]
    R=rows(inner(48-wd*x),48-wd*x,w*wd,L)
    for q in range(a_,b_):
        for s in ((q,-q) if q else (0,)): rin[:,:,MM+s]=R[:,KO:KO+KU+1,M+s]
rho=rin+rout;print('|rho_in|, |rho_out|, |sum| (value part) by k: '+' | '.join('%.0e %.0e %.0e'%tuple(np.linalg.norm(a[0,k]) for a in (rin,rout,rho)) for k in range(KU+1)))
print('   low orders m=0..3 of the sum, k=0,1,2,3: '+' | '.join(' '.join('%.0e'%abs(rho[0,k,MM+q]) for q in range(4)) for k in range(4)))
P=5;gx,gw=np.polynomial.legendre.leggauss(12);br=np.unique(np.r_[1+47*np.linspace(0,1,40),48+np.r_[.25,.5,1,1.5,2.2,3,4,5.5,7.5,10,14,20,28,40,60,90,140,220,400,800],48-np.r_[.15,.35,.7]]);t=np.sort(np.r_[[1.]*P,br,[48.]*(P-2),[br[-1]]*P]);n=len(t)-P-1;q=(br[:-1,None]+np.diff(br)[:,None]*(gx+1)/2).ravel();wq=(np.diff(br)[:,None]*gw/2).ravel();B=BSpline(t,np.eye(n),P);cut=slice(2,-1)        # free constant value at the far end for m=0 is allowed: keep the last-but-one spline
Bd=[(B.derivative(d) if d else B)(q).T for d in range(3)];e0,e1=B(48.),B.derivative(1)(48.);ir=1/q;Wq=2*np.pi*q*wq;tot=np.zeros(KU+1);bm=np.zeros(MM+1)
for mm in range(MM+1):
    X=(mm*(Bd[1]*ir-Bd[0]*ir**2),Bd[2],(mm*mm*Bd[0]*ir-Bd[1])*ir,mm*(Bd[1]-Bd[0]*ir)*ir);GH=sum((v*Wq)@v.T for v in X);GL=sum((v*Wq)@v.T for v in (mm*Bd[0]*ir,Bd[1]));N0=np.eye(n)[2:-2]
    if mm==0: N0=np.concatenate([np.eye(n)[2:-2],np.ones((1,n))*(np.arange(n)>=n-2)])                       # m=0: psi may tend to a constant at infinity (swirl inside)
    for c_,ks in ((0.,[0]),(C0,range(1,KU+1))):
        H=N0@(ETA*nu*GH+c_*GL)@N0.T;f=sl.cho_factor(H+1e-15*np.trace(H)*np.eye(len(H)));E=np.array([N0@e0,N0@e1]);G2=E@sl.cho_solve(f,E.T)
        for k in ks:
            for s in ((mm,-mm) if mm else (0,)): v=rho[:,k,MM+s];e=(np.conj(v)@G2@v).real*(2 if k else 1);tot[k]+=e;bm[mm]+=e
log('interface part of |F(ubar)|_Z\' = %.2e ; by harmonic '%tot.sum()**.5+' '.join('%d:%.1e'%(k,v**.5) for k,v in enumerate(tot)));log('by |m|: '+' '.join('%d-%d:%.1e'%(a,b_,bm[a:b_].sum()**.5) for a,b_ in ((0,1),(1,4),(4,16),(16,48),(48,100),(100,MM+1))))

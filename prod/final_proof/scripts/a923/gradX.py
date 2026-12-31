"""923: guaranteed bound of  |grad X_s|_{L^2(r > 12441)} ,  X_s = steady part of  sum beta_i^(1/2) c_i x_i , |c| <= 1  (Proposition 4.4).
 The steady stream function is  S_i + chi a_i T_0  (S_i: spline of degree 11 in (rho, x) , T_0: derivative of the explicit wake, chi = erfc(-3 ln(r/3e9))/2).
 Spline part.  With  k = 1/Theta_x , H = Theta_rho/Theta_x , p_ij = d_rho^i d_x^j S  the second derivatives at fixed theta are
    S_tt = k^2 (p02 - m p01) , m = Theta_xx/Theta_x ;   S_rt = k (p11 - H p02 - (h1 - H m) p01) , h1 = Theta_rho,x/Theta_x ;   S_rr = p20 - 2 H p11 + H^2 p02 - h2 p01 , h2 = Theta_rho,rho/Theta_x - 2 H h1 + H^2 m ;   S_r = p10 - H p01 ,
 and |D^2 S| <= ( |S_tt| + 2^(1/2) (|S_rt| + |S_t|) + |S_rr| + 2 |S_r| ) / r^2 .  Every cell is cut into SR x SX parts, and there the factors are replaced by upper bounds (in S_tt m = m0 + (m - m0) with the value m0 in the middle) and the squares of the polynomials are integrated exactly (12 x 12 Gauss nodes, degree 22).
 The B-splines at the nodes are computed in ball arithmetic ; the sums over the coefficients are made in double precision, the sums of the absolute values bound the rounding.
 Explicit part: the majorants of wakearb.py.          usage: gradX.py tZ.npz tA.npz explicit_wake.npz"""
import sys,time;from wakearb import *;import wakearb
SR,SX=3,2
t0=time.time();z=np.load(sys.argv[1]);PD=int(z['PD']);nx=int(z['nxi']);rk=z['rk'];c=z['c'][:35,:,:,0];assert PD==11
beta=np.load(HERE+'/../a909/beta916.npz')['beta'][:35]/(1-.003);sb=np.sqrt(beta)*(1+1e-15);kr=np.log(rk);print('coefficients',c.shape,c.dtype,', radial knots',len(rk),'%.6g .. %.6g'%(rk[0],rk[-1]))
nB=nx+PD;C=np.zeros((35,c.shape[1],nB));n=c.shape[2];C[:,:,1:-1]=c.astype(float) if n==nB-2 else np.nan;assert np.isfinite(C).all() and np.array_equal(C[:,:,1:-1],c)
ctx.prec=100;Q=12;G=[arb.legendre_p_root(Q,Q-1-i,weight=True) for i in range(Q)];gn=[g[0] for g in G];gw=np.array([float(g[1].mid()) for g in G]);assert float(gn[0].mid())<float(gn[1].mid())
def bsp(t,p,j,u,der):
    """values of the der-th derivative of the B-splines j-p..j of degree p at u in [t_j,t_j+1] (balls)"""
    N=[arb(1)]
    for d in range(1,p-der+1):
        o=[arb(0)]*(d+1)
        for r in range(d):
            a,b=t[j+r+1],t[j+r+1-d];x=N[r]/(a-b);o[r]+=(a-u)*x;o[r+1]+=(u-b)*x
        N=o
    for d in range(p-der+1,p+1):                                                           # derivatives raise the degree
        o=[arb(0)]*(d+1)
        for r in range(d): x=N[r]*d/(t[j+r+1]-t[j+r+1-d]);o[r]-=x;o[r+1]+=x
        N=o
    return N
tx=[arb(0)]*PD+[arb(i)/nx for i in range(nx+1)]+[arb(1)]*PD;NX=nx*SX;BX=np.zeros((3,NX*Q,nB))
for l in range(NX):
    i=l//SX
    for q in range(Q):
        u=(l+(1+gn[q])/2)/NX
        for d in range(3): BX[d,l*Q+q,i:i+PD+1]=[float(x.mid()) for x in bsp(tx,PD,i+PD,u,d)]
wx=np.tile(gw/(2*NX),NX);i0=int(np.searchsorted(rk,12441.*(1+1e-12)))-1;assert rk[i0]<=12441;tr=[arb(float(kr[0]))]*PD+[arb(float(v)) for v in kr]+[arb(float(kr[-1]))]*PD;print('cells from r = %.6g (%.0fs)'%(rk[i0],time.time()-t0),flush=True)
def geom(r):
    """C, gamma and their derivatives with respect to rho = ln r (balls) ; Theta = C ((1-d) x + d sinh(g x)/g) , Theta(1) = pi"""
    d=arb(2)/100;C_=1/(1/(arb(22)/10)**2+r*r/(4*(r+100))).sqrt();K=(arb.pi()/C_-(1-d))/d;f=lambda g:g.sinh()/g;m=arb(float((2*K).log().mid()));
    for _ in range(80): m=arb(float((m-(f(m)-K.mid())/(m.cosh()/m-m.sinh()/m**2)).mid()))
    lo,hi=m,m;w=float(K.rad())/float((m.cosh()/m-m.sinh()/m**2).mid())*1.01+1e-14
    while not f(arb(float(m.mid())-w))<K: w*=1.5
    while not f(arb(float(m.mid())+w))>K: w*=1.5
    return C_,arb(float(m.mid()),w)
def bounds(r,h):
    """upper bounds of the factors on the cells of the ring r .. r e^h: arrays over the angular cells"""
    R=arb(r)*(arb(h)*arb('0.5')).exp();R=arb(float(R.mid()),float(R.mid())*(np.exp(h/2)-1)*1.0001);C_,g=geom(R);d=arb(2)/100;S0,H0=g.sinh(),g.cosh();s1=H0/g-S0/g**2;s2=S0/g-2*H0/g**2+2*S0/g**3
    # C^-2 = 1/2.2^2 + r^2/(4(r+100)) :  C' = - C^3 f , f = r^2 (r+200)/(8 (r+100)^2) , r f' = r^2 (r^2+300 r+40000)/(8 (r+100)^3) ;   sinh(g)/g = K = (pi/C - (1-d))/d
    f=R*R*(R+200)/(8*(R+100)**2);C1=-C_**3*f;C2=-3*C_*C_*C1*f-C_**3*R*R*(R*R+300*R+40000)/(8*(R+100)**3);K1=-arb.pi()*C1/(d*C_**2);K2=-arb.pi()/d*(C2/C_**2-2*C1*C1/C_**3);g1=K1/s1;g2=(K2-s2*g1*g1)/s1;out=[]
    Cm,gm=geom(arb(float(r*np.exp(h/2))))
    for i in range(NX):
        x=arb((i+.5)/NX,.5001/NX);S,H_=(g*x).sinh(),(g*x).cosh();Tx=C_*((1-d)+d*H_);Txx=C_*d*g*S;a0=(1-d)*x+d*S/g;a1=x*H_/g-S/g**2;a2=x*x*S/g-2*x*H_/g**2+2*S/g**3
        Tr=C1*a0+C_*d*g1*a1;Txr=C1*((1-d)+d*H_)+C_*d*g1*x*S;Trr=C2*a0+2*C1*d*g1*a1+C_*d*(g2*a1+g1*g1*a2);H=Tr/Tx;m=Txx/Tx;h1=Txr/Tx;xm=arb((i+.5)/NX);m0=float((d*gm*(gm*xm).sinh()/((1-d)+d*(gm*xm).cosh())).mid())
        out.append([mag(1/Tx),mag(Tx),m0,mag(m-m0),mag(H),mag(h1-H*m),mag(Trr/Tx-2*H*h1+H*H*m)])
    return np.array(out).T
names=['tt','tt01','rt11','rt02','rt01','t','rr20','rr11','rr02','rr01','r10','r01'];N2=[{k:np.zeros((35,35)) for k in names} for _ in range(2)];E2=[dict.fromkeys(names,0.) for _ in range(2)];gam=2.**-52*200;ctx.prec=64
for e in range(i0,len(rk)-1):
    cc=C[:,e:e+PD+1];N,Er=[v[int(rk[e+1]>1.8e8)] for v in (N2,E2)]                              # the regions r < 1.8e8 and r > 1.8e8 (up to one cell) separately
    for l in range(SR):
        h=float(kr[e+1]-kr[e])/SR;r=float(np.exp(kr[e]+l*h));k,Tx,m0,dm,H,h1,h2=bounds(r*(1-1e-14),h*(1+1e-10));ctx.prec=100;Br=np.zeros((3,Q,PD+1))
        for q in range(Q):
            u=tr[e+PD]+(tr[e+PD+1]-tr[e+PD])*(l+(1+gn[q])/2)/SR
            for d in range(3): Br[d,q]=[float(x.mid()) for x in bsp(tr,PD,e+PD,u,d)]
        ctx.prec=64;w=gw[:,None]*h/2*(1+1e-12)*wx[None];p,pa={},{}                                # d rho d x
        for (a,b) in ((1,0),(0,1),(2,0),(1,1),(0,2)): p[a,b]=np.einsum('qa,iab->iqb',Br[a],cc)@BX[b].T*sb[:,None,None];pa[a,b]=np.einsum('qa,iab->iqb',abs(Br[a]),abs(cc))@abs(BX[b]).T*sb[:,None,None]
        m_=np.repeat(m0,Q)[None,None];p['tt']=p[0,2]-m_*p[0,1];pa['tt']=pa[0,2]+abs(m_)*pa[0,1]
        for nm,ab,f in (('tt','tt',k*k),('tt01',(0,1),k*k*dm),('rt11',(1,1),k),('rt02',(0,2),k*H),('rt01',(0,1),k*h1),('t',(0,1),k),('rr20',(2,0),1+0*k),('rr11',(1,1),2*H),('rr02',(0,2),H*H),('rr01',(0,1),h2),('r10',(1,0),1+0*k),('r01',(0,1),H)):
            W=np.sqrt(np.repeat(f*f*Tx/r**2,Q)[None]*w)*(1+1e-12);y=(p[ab]*W[None]).reshape(35,-1);N[nm]+=y@y.T;Er[nm]+=float(((gam*pa[ab]*W[None])**2).sum())          # dA/r^4 = Theta_x d rho d x / r^2
S2=2**.5;spl=[]
for N,Er in zip(N2,E2):
    n_={k:S2*(float(np.linalg.eigvalsh(v)[-1])**.5+Er[k]**.5)*(1+1e-9) for k,v in N.items()};print('norms over both half planes:',' '.join('%s %.4g'%(k,v) for k,v in n_.items()),'; rounding %.1e (%.0fs)'%(max(Er.values())**.5,time.time()-t0))
    spl.append(n_['tt']+n_['tt01']+S2*(n_['rt11']+n_['rt02']+n_['rt01']+n_['t'])+n_['rr20']+n_['rr11']+n_['rr02']+n_['rr01']+2*(n_['r10']+n_['r01']))
print('spline part: |D^2 S| <= %.4f for r < 1.8e8 , %.4f beyond'%tuple(spl))
# explicit part, r > 1.8e8 (for smaller radii chi < 1e-31)
ctx.prec=420;w=Wake(np.load(sys.argv[3]),'T',M=400).setR(1.8e8);par=z['par'][:35]+np.load(sys.argv[2])['par'][:35];a=float((beta*par[:,0]**2).sum())**.5*(1+1e-12);assert abs(par[:,1:]).max()==0;R=1.8e8;q=w.q;n2=lambda e,p:(4*q*w.int(e,p,2))**.5
# int_{r>R} |f|^2 with |f(x,.)|_2 <= n x^-s : n^2 R^(1-2s)/(2s-1) ; potential part |D^2 P| <= c2/r^2 in every direction: (2 c2^2 * 2 pi/(2 R^2))^(1/2) for each entry
wk=n2(dy(u1),2)*2**.5*R**-.25+S2*n2(dx(u1),3)*(2/3)**.5*R**-.75+n2(dx(u2),4)*(2/5)**.5*R**-1.25;c1,c2=w.pot(1),w.pot(2);psi=w.sup(L,0)+1.+1e-3;U1,U2=w.sup(u1,1),w.sup(u2,2)
print('T_0 for r > 1.8e8: s|u1| <= %.4g , s^2|u2| <= %.4g , r|D P| <= %.4g , |psi| <= %.4g ; a = (sum beta a_i^2)^(1/2) = %.5g ; |D^2 T_0|_2 <= %.4g'%(U1,U2,c1,psi,a,wk+2*c2*np.pi**.5/R))
ex=a*(wk+2*c2*np.pi**.5/R+2*1.7*(U1+c1+1)*1e-3+6.3*psi*np.pi**.5/R);print('explicit part: %.4f ; together |grad X_s|_2 <= %.4f (%.0fs)'%(ex,(spl[0]**2+(spl[1]+ex)**2)**.5,time.time()-t0))

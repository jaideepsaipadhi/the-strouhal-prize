"""916: condition (A) for all fields, with every step bounded (cell2.py with exact integrals instead of a quadrature).
 On a cell the flow is replaced by polynomials (their distance from the orbit is paid from the reserve, formerr.py, flowerr.py), the form is then an analytic matrix function C~(x), and
   int p C~^{-1} p^T  <=  int p (2 Y - Y^T C~ Y) p^T + int p R^T C~^{-1} R p^T ,   R = 1 - C~ Y ,
 for ANY matrix function Y(x).  The cell is cut into boxes; on each box C~ is replaced by the polynomial that interpolates it at NC x NC points minus (error).1 , Y is the polynomial that interpolates C~^{-1} at ny x ny points, so R is small,
 the first integral is done by a Gauss rule, and the second is bounded by sup |R|^2 sup |C~^{-1}|.  |R| < 1 on the whole box also proves C~ > 0 there.     usage and env as for cell2.py
 env RIG=1: with all error terms (0: only for comparisons with cell2.py)"""
import sys;from cell2 import *
from ddla import DD,gemm,syrk,chol,trsm,tmapD,restrictL
from formerr import form_err,form_val,diagonal,KG,KP
KQ_=float(os.environ.get('KQ','1e-4'));EGM=float(os.environ.get('EGM','5e-3'));KFL=[float(v) for v in os.environ.get('KFL','1e-3,5e-3,5e-2').split(',')]                       # parts of the penalty of phi that pay for the error of the flow
NQ3=24;NM=int(os.environ.get('NM','18'));NFS=[int(v) for v in os.environ.get('NFS','10,14,18').split(',')];NCS=[int(v) for v in os.environ.get('NCS','14,18,22').split(',')];NYS=[int(v) for v in os.environ.get('NYS','7,9,11').split(',')]
KAPM=float(os.environ.get('KAPM','3e-4'));ECM=float(os.environ.get('ECM','3e-4'));PRM=float(os.environ.get('PRM','.02'));KFU=1e-3;FT=float(os.environ.get('FT','1'));DBG=int(os.environ.get('DBG','0'));CART=int(os.environ.get('CART','0'));RIG=int(os.environ.get('RIG','1'));MXB=int(os.environ.get('MXB','200'))       # wanted: kappa, error of the interpolation of C~ (scaled), price of the flow / reserve ; largest number of boxes of a cell
if RIG: assert KG>0 and KP>0,'KGP must be set'
def lagr(n,x):
    """values at x of the Lagrange polynomials of the n Gauss points"""
    return legvander(x,n-1)@np.linalg.inv(legvander(leggauss(n)[0],n-1))
ten=lambda A,B:np.einsum('qi,sj->qsij',A,B).reshape(A.shape[0]*B.shape[0],-1)
gq3,wq3=leggauss(NQ3);g5=np.cos(np.pi*np.arange(5)/4);_c={}
def tab(name,*k):
    """tables that are used again and again"""
    if (name,)+k not in _c:
        if name=='q': v=ten(lagr(k[0],gq3),lagr(k[0],gq3))                                      # n x n Gauss points -> points of the Gauss rule
        elif name=='y': g=leggauss(k[0])[0];v=ten(lagr(k[1],g),lagr(k[1],g))                      # nc x nc -> ny x ny points
        elif name=='l': g=np.linalg.inv(legvander(leggauss(k[0])[0],k[0]-1));v=np.kron(g,g)       # -> Legendre coefficients
        elif name=='L': v=float(abs(legvander(np.linspace(-1,1,2001),k[0]-1)@np.linalg.inv(legvander(leggauss(k[0])[0],k[0]-1))).sum(1).max())*1.001                 # Lebesgue constant
        elif name=='c': x=np.cos(np.pi*(np.arange(k[1])+.5)/k[1]);v=lagr(k[0],x),x                                       # Gauss points -> Chebyshev points
        _c[(name,)+k]=v
    return _c[(name,)+k]
def supconst(n,d):
    """K(d,n) = sup { |p(x)| : deg p <= d , |p| <= 1 at the n Gauss points , |x| <= 1 }"""
    from scipy.optimize import linprog
    g=leggauss(n)[0];A=legvander(g,d);b=0.
    for x in np.r_[1.,np.linspace(.9,1,11)[:-1]]:
        r=linprog(np.ones(2*n),A_eq=np.c_[A.T,-A.T],b_eq=legvander(np.array([x]),d)[0],bounds=(0,None),method='highs');b=max(b,r.fun)
    return 1.01*b
KD=np.array([supconst(NQ3,d) for d in range(NQ3)]) if RIG else np.full(NQ3,1.5)
RHB=[1.5,2.,2.5,3.,4.,5.,7.,10.]                                                               # parameters of the Bernstein ellipses that are tried
def grow(u,v,R):
    """g with |P_i| <= g^i on the image of the Bernstein ellipse E_R of [-1,1] in the coordinate u + (v-u)(w+1)/2, for [u,v] in [-1,1]:  |z-1|+|z+1| = g + 1/g is convex, so it is largest on the boundary (400 points and the Lipschitz constant 2)"""
    if u==-1 and v==1: return R
    w=R*np.exp(1j*np.linspace(0,np.pi,401));z=u+(v-u)*(.5*(w+1/w)+1)/2;q=.5*((abs(z-1)+abs(z+1)).max()+2*(v-u)/2*R*np.pi/800);return q+np.sqrt(q*q-1)
def epsarb(r,outer):
    """(eps, eps_rho, r^2 Lap eps) and the same for eps0, for a ball r (real or complex) ; outer: r >= XS (eps constant up to exp(-6000))"""
    from form import E1,DE,XS,PP,EM,Z0,ZL,PAL
    assert EM==1 and PP==2;A=type(r);one=A(1)
    if outer: o=[one*(E1+DE),one*0,one*0]
    else: s=one-r/XS;f=one*E1+(one-s*s)*DE;f1=s*(2*DE/XS);f2=-one*(2*DE/XS**2);u=(r-1)/ZL;g=(-u*u).exp();gr=-u*2/ZL*g;grr=(u*u*4-2)/(ZL*ZL)*g;d=one*Z0-f;lap=f1/r+f2;o=[f+g*d,r*gr*d+(one-g)*f1*r,r*r*((one-g)*lap-gr*f1*2+d*(grr+gr/r))]
    if AL: q=r/RAL;l=q.log();qp=(l*PAL).exp();o+=[(qp-1-l*PAL)*AL,(qp-1)*(AL*PAL),qp*(AL*PAL**2)]
    return o
def epsbound(x0,x1,t,n=12):
    """upper bounds of the absolute values of epsarb and of nu/r^2 for rho within the distance t (complex) of [x0,x1]"""
    from flint import arb,acb,ctx
    ctx.prec=60;b=None;h=(x1-x0)/n
    for i in range(n):
        c=x0+(i+.5)*h;rho=acb(arb(c,h/2+t),arb(0,t)) if t else arb(c,h/2);r=rho.exp();v=[float(abs(a).upper()) for a in epsarb(r,x0>=np.log(form.XS)-1e-9)]+[float(abs(nu/(r*r)).upper())];b=v if b is None else [max(p,q) for p,q in zip(b,v)]
    return b
def nrm(A):
    """upper bound of the spectral norms of the matrices A[n]"""
    a=abs(A);return np.sqrt(a.sum(1).max(1)*a.sum(2).max(1))
fro=lambda A:float(np.nan_to_num(np.sqrt((A*A).sum()),nan=1e300,posinf=1e300))
def cart(tt):
    """u = M w for w = (r^2 psi_xx, r^2 psi_xy, r^2 psi_yy, r psi_x, r psi_y, psi): matrices M (n,6,6).  Far out the form is extremely anisotropic, and its axes are nearly those of x and y ; then the bounds are made for M^T C~ M"""
    c,s,o=np.cos(tt),np.sin(tt),0*tt;return np.array([[c*c,2*c*s,s*s,c,s,o],[-c*s,c*c-s*s,c*s,-s,c,o],[s*s,-2*c*s,c*c,-c,-s,o],[o,o,o,c,s,o],[o,o,o,-s,c,o],[o,o,o,o,o,o+1]]).transpose(2,0,1)
def cartabs(c,s): return np.array([[c*c,2*c*s,s*s,c,s,0],[c*s,c*c+s*s,c*s,s,c,0],[s*s,2*c*s,c*c,c,s,0],[0,0,0,c,s,0],[0,0,0,s,c,0],[0,0,0,0,0,1.]])
def tocart(C,M):
    """M^T C M for C (n, 6 N, 6 N)"""
    n,q=C.shape[0],C.shape[1]//6;C=np.matmul(M.transpose(0,2,1),C.reshape(n,6,-1)).reshape(n,6*q,6*q).transpose(0,2,1);C=np.matmul(M.transpose(0,2,1),C.reshape(n,6,-1)).reshape(n,6*q,6*q);return .5*(C+C.transpose(0,2,1))
def extra(L,H,beta,w):
    """the harmonics >= H of the functionals that are carried in a cell: those with  sum beta_i L^2 w > 1e-15 ; the rest is part of the error of the functionals (mode8.py)"""
    return np.array([h for h in range(H,L.shape[2]) if (beta*(L[:,:,h]**2).max((0,1))).sum()*w>1e-15],int)
z30=lambda v:tuple(0. if a<1e-30 else a for a in v)
class Sums:
    """the Gauss sums of a cell over its boxes: append() adds one box (nothing large is stored)"""
    def __init__(q,s,fp,Tf): q.s,q.fp,q.Tf,q.n,q.eg=s,fp,Tf,0,0.;H=s.H;N=s.off[-1];nf=(QF+1)**2;q.nF=nF=s.nfun if fp is not None else 0;q.Gm,q.Gf,q.Gx,q.Nff,q.GP,q.GF=np.zeros((N,H,N,H)),np.zeros((nf,H,nf,H)),np.zeros((N,H,nf,H)),np.zeros((nF,nF)),np.zeros((N*H,nF)),np.zeros((nf*H,nF))
    def __len__(q): return q.n
    def append(q_,item):
        q_.n+=1;s,fp,Tf,nF,Gm,Gf,Gx,Nff,GP,GF=q_.s,q_.fp,q_.Tf,q_.nF,q_.Gm,q_.Gf,q_.Gx,q_.Nff,q_.GP,q_.GF;H=s.H;nf=(QF+1)**2;Z,Q0,Vx,Vy,rr,tt,qw,box,eg_,zx=item;q_.eg=q_.eg+eg_
        np_=len(rr);V=[np.einsum('iq,jp->ijqp',Vx[:a],Vy[:c]).reshape(a*c,-1) for a,c in s.sets];Vf=np.einsum('iq,jp->ijqp',Vx[:QF+1],Vy[:QF+1]).reshape(nf,-1);Zm=Z.reshape(-1,6*H,6*H)
        for f in range(6):
            for g in range(f,6): Gm[s.off[f]:s.off[f+1],:,s.off[g]:s.off[g+1]]+=((V[f][:,None]*V[g][None]).reshape(-1,np_)@Z[:,f,:,g].reshape(np_,-1)).reshape(s.nv[f],s.nv[g],H,H).transpose(0,2,1,3)
        if Tf:
            ZP=np.matmul(Zm,Q0.transpose(0,2,1));Gf+=((Vf[:,None]*Vf[None]).reshape(-1,np_)@np.matmul(Q0,ZP).reshape(-1,H*H)).reshape(nf,nf,H,H).transpose(0,2,1,3);ZP=ZP.reshape(-1,6,H,H)
            for f in range(6): Gx[s.off[f]:s.off[f+1]]+=((V[f][:,None]*Vf[None]).reshape(-1,np_)@ZP[:,f].reshape(np_,-1)).reshape(s.nv[f],nf,H,H).transpose(0,2,1,3)
        if nF:
            Fu=fp(rr,tt,box);Fe=Fu[:,H:];Fu=Fu[:,:H]                                    # (points, H, functionals): density of the functionals on psi_rr and on psi_tt
            if abs(Fu).max()>0:
                Z4=Z.reshape(-1,6,H,6,H);ZFu=np.matmul((Z4[:,:,:,0]+Z4[:,:,:,2]).reshape(-1,6*H,H),Fu)
                if zx is not None: z_=zx[0].reshape(-1,6,H,Fe.shape[1]);Nff+=np.einsum('g,gai,gaj->ij',qw**2,Fe,np.matmul((z_[:,0]+z_[:,2]).transpose(0,2,1),Fu)+np.matmul(zx[1],Fe),optimize=True);ZFu=ZFu+np.matmul(zx[0],Fe)
                z4=ZFu.reshape(-1,6,H,nF);Nff+=np.einsum('g,gai,gaj->ij',qw**2,Fu,z4[:,0]+z4[:,2],optimize=True);ZF4=ZFu.reshape(-1,6,H*nF);GP+=np.concatenate([((V[f]*qw)@ZF4[:,f]).reshape(s.nv[f]*H,nF) for f in range(6)]);GF+=((Vf*qw)@np.matmul(Q0,ZFu).reshape(-1,H*nF)).reshape(nf*H,nF)
class Cells3(Cells):
    def __init__(s,sd):
        super().__init__(sd,NQ3);s.wr=None;s.nfun=0;s.nslot=0;s.used=0;s.count=0;s.tm=np.zeros(6);s.pw=None;s.reset()
        if RIG:
            import flowerr;s.FE=flowerr.FlowErr(E_('RB',48)*1.03);s.coef=flowerr.coef
            if KMF(E_('RB',48))==0: s.FE0=flowerr.FlowErr(E_('RB',48)*1.03,[f for f in os.environ['FILES'].split(',') if abs(np.load(f)['c'][0,:,:,0]).max()>0],s.FE)            # the steady part of the flow alone (files that carry harmonic 0)
    def reset(s): s.rho=s.kap=s.cin=s.eC=s.sR=s.eQ=s.kf=0.;s.eF=np.zeros(3);s.bad=0;s.price=np.zeros(4);s.nbox={};s.nch={};s.npt=0;s.tmin=1e9
    def join(s,st):
        """the statistics of one more cell"""
        for k,v in st.items():
            if k in ('nbox','nch'):
                for i,j in v.items(): getattr(s,k)[i]=getattr(s,k).get(i,0)+j
            elif k in ('npt','bad'): setattr(s,k,getattr(s,k)+v)
            elif k=='tmin': s.tmin=min(s.tmin,v)
            else: setattr(s,k,np.maximum(getattr(s,k),v) if isinstance(v,np.ndarray) else max(getattr(s,k),v))
    def tailmax(s,cf,box,x0,h1):
        """tailk.maxima as guaranteed bounds for the polynomials, on 12 x 16 patches of a box ; and the smallest radius of the patches.
        All quantities are suprema of linear functionals of polynomials f.  In x = cos(phi) a polynomial of degree n is a trigonometric one, |f''| <= n^2 F with F = sup |f| (Bernstein), so linear interpolation between the points phi_j = pi (j+1/2)/N
        gives  |f| <= max(neighbours) + (pi n/N)^2 F/8 .  F and the maxima over the time: maximum over the grid divided by cosines (Ehlich and Zeller).
        The velocity is r = exp(rho) times a polynomial ; r is replaced by its Taylor polynomial of degree 6 about the middle of the strip (relative error < 1e-7 for h1 < 1/2)"""
        n=cf.shape[-1];a0,a1,c0,c1=box;NX,NY,NT=144,128,160 if KB<9 else 224;assert h1<.5;ch=lambda N:np.cos(np.pi*(np.arange(N)+.5)/N);y=a0+(a1-a0)*(ch(NX)+1)/2;cf=cf[:5,:2*KB+1];A,B_=legvander(y,n-1),legvander(c0+(c1-c0)*(ch(NY)+1)/2,n-1);R=np.exp(x0+h1*(y+1)/2);f=np.einsum('qi,sj,fkij->fkqs',A,B_,cf,optimize=True);f[:2]*=R[:,None];f=f.reshape(5,2*KB+1,-1)
        t=2*np.pi*np.arange(NT)/NT;T=np.ones((2*KB+1,NT))
        for k in range(1,KB+1): T[2*k-1],T[2*k]=2**.5*np.cos(k*t),2**.5*np.sin(k*t)
        q_=lambda F:F.reshape(F.shape[:-1]+(NX,NY));U=np.empty(NX*NY);S=U.copy();D=U.copy()
        for q in range(0,NX*NY,1024): w=slice(q,q+1024);g=np.tensordot(f[:,:,w].transpose(0,2,1),T,1);S_=np.sqrt(g[3]**2+.25*(g[4]-g[2])**2);U[w]=np.sqrt((g[0]**2+g[1]**2).max(1));S[w]=S_.max(1);D[w]=(S_+.5*abs(g[2]+g[4])).max(1)
        a=np.sqrt(.5)*np.stack([f[:,1::2],f[:,2::2]]);q=(a**2).sum(0);d=((a[:,4]-a[:,2])**2).sum(0);V=np.stack([U,S,D]+[np.sqrt(v[l]) for v in (q[0]+q[1],2*q[3]+.5*d,2*q[3]+q[2]+q[4]) for l in range(KB)]);V[:3]/=np.cos(np.pi*KB/NT)
        F=V.max(1)*(1+1e-6)/np.cos(np.pi*(n+5)/(2*NX))/np.cos(np.pi*(n-1)/(2*NY));add=F*(1e-6+((np.pi*(n+5)/NX)**2+(np.pi*(n-1)/NY)**2)/8);V=V.reshape(-1,NX,NY);P=np.stack([np.stack([V[:,max(p-1,0):p+13,max(r_-1,0):r_+9].max((1,2)) for r_ in range(0,NY,8)],1) for p in range(0,NX,12)],1).reshape(len(V),-1)+add[:,None]
        rm=np.repeat([np.exp(x0+h1*(a0+(a1-a0)*(np.cos(np.pi*min(p+13,NX)/NX)+1)/2+1)/2) for p in range(0,NX,12)],NY//8);return (P[0],P[1],P[2],P[3:3+KB],P[3+KB:3+2*KB],P[3+2*KB:]),rm
    def strip(s,ra,rb,th,K1n=99):
        sd=s.s;K1=K1F(ra);KM=KMF(ra);m_=s.md.setdefault(KM,Modes(KM));H=2*K1+1;N=m_.N;hk=m_.k[:H];s.H=H;x0,x1=np.log(ra),np.log(rb);h1=x1-x0;nc=len(th)-1;X=Leg(sd+2,h1);out=[];rat=lambda g:np.exp(x0+h1*(g+1)/2);pw=np.array([-1.,-1,0,0,0,1,1]);fl=[]
        for nf in NFS:                                                                      # the flow as polynomials:  u_r/r , u_t/r , .. , r W_r , r W_t
            g=leggauss(nf)[0];rF=rat(g);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];fl.append((BF,)+((lambda c:(c,)+(s.FE(x0,x1,th,c) if KM else s.FE0(x0,x1,th,c)))(s.coef(BF if KM else BF*(np.arange(KB+1)==0)[None,:,None,None,None])) if RIG else ()))
        eb=epsbound(x0,x1,0.);ep=z30((eb[0],eb[1],0.,eb[2]));two=AL and rb>RAL*1.0001;cr=1.875/np.log(form.CHI[1]/form.CHI[0]) if form.CHI[1] and rb>form.CHI[0] else None;ep2=z30((eb[3],eb[4],0.,eb[5])) if two else None
        def poly(n,g,q,BF):
            """the polynomial flow at the tensor points g x q (in [-1,1]^2) of cell n: radii, angles, fields as cform wants them"""
            nf=BF.shape[2];r=rat(g);b=np.einsum('qi,sj,fkij->fkqs',lagr(nf,g),lagr(nf,q),BF[:,:,:,n],optimize=True)/(r[None]**pw[:,None])[:,None,:,None];return np.repeat(r,len(q)),np.tile(th[n]+(th[n+1]-th[n])*(q+1)/2,len(g)),b.reshape(7,KB+1,-1)
        CD=os.environ.get('CELLD');S_K='rho kap cin eC sR eQ kf eF price nbox nch npt tmin bad'.split()                       # CELLD: every finished cell is stored there (with the statistics), so an interrupted strip can go on
        for n in range(nc):
            fc_=f'{CD}/x_{ra:.6g}_{n}.npy' if CD else None
            if CD and os.path.exists(fc_):
                q_=np.load(fc_,allow_pickle=True).item();out.append(q_['F']);s.join(q_['st']);s.pen.update(q_['pen']);continue
            if CD: keep_={k:getattr(s,k) for k in S_K};s.reset()
            t0=time.time();h2=th[n+1]-th[n];Y=Leg(sd+2,h2);wh=(ra,th[n]);BF=fl[-1][0]
            # penalties from a coarse set of points, as in cell2.py
            rr,tt,b=poly(n,g5,g5,BF);C,PM=s.low(m_,H,rr,tt,b,wh);g1,g0=gq(sd+1)**2,gq(sd)**2;cap=nu*(1-ETA)/rb**2/max(g1*h1*h1,g1*h2*h2,g0*(h1*h1+h2*h2)/2);pmin=lambda C:max(-np.linalg.eigvalsh(C[:,3:5,:,3:5].reshape(-1,2*H,2*H))[:,0].min(),1e-3*cap);thf=lambda sm:min(max(np.sqrt(sm*cap),1.3*sm,.25*cap),.75*cap)
            th_=thf(pmin(C));ev_=epst(rr,tt);Wm=np.abs(np.einsum('kn,kt->nt',b[2]+b[4],m_.ph).real).max(1);gf=gq(QF)**2;xf=.5*max(ev_[3].max(),0)+KPSI*(Wm**2*(ev_[1]**2+ev_[2]**2)).max()/max(th_,1e-30);hm=max(h1*h1,h2*h2);tp=1e-3*cap/(g0*hm);cf=ev_[0].min()*(1-DEL)/(gf*hm);Tf=min(3*xf+.02*cf,.25*cf) if abs(np.array(ev_[1:])).max()>0 else 0.
            kq=KQ_ if RIG else 0.;KF=KFL[0]*Tf if RIG else 0.
            def phipen(PM,n_):
                P=[q[:,:H][:,:,:,:H].reshape(n_,H,6*H) for q in PM];return (Tf*(1-kq)-KF)*np.matmul(P[0].transpose(0,2,1),P[0])-Tf*(1+kq)*gf*(h1*h1*np.matmul(P[1].transpose(0,2,1),P[1])+h2*h2*np.matmul(P[2].transpose(0,2,1),P[2]))
            Cp=C.reshape(-1,6*H,6*H)+phipen(PM,len(rr));sm=pmin(Cp.reshape(-1,6,H,6,H));th_=thf(sm);Th=th_*(hk<=K1n);s.fcap=max(getattr(s,'fcap',(0,)),(xf/cf,ra,th[n]));s.caps.append((sm/cap,ra,th[n]));T1,T2,Tp=Th,Th,np.full(H,tp)
            def price(T1,T2):
                dp=np.zeros((6,H));dp[3]+=T1-Tp*g0*h1*h1;dp[4]+=T2-Tp*g0*h2*h2;dp[0]-=T1*g1*h1*h1;dp[1]-=T1*g0*h2*h2+T2*g0*h1*h1;dp[2]-=T2*g1*h2*h2;dp[5]+=Tp;return dp
            dg=np.zeros(6);dgm=lambda T1,T2:Cp+np.diag(price(T1,T2).ravel()-np.repeat(dg,H))
            if RIG:                                                                          # price of the replacement of the flow by polynomials ; the lowest degree for which it is small
                fun_=2*KFU*ETA*nu/ra**2*np.array([1,0,1,0,0,0.])*(s.fun is not None and x0<s.fun.b)       # KFU eta nu |Laplace psi|^2 is kept for the replacement of the functionals by polynomials
                def choose(res):
                    """res: what the coefficients of |D^2 psi|^2, psi_rho^2, psi_theta^2 can spare (relative) -> index in NFS, KF/Tf, price"""
                    sc_=np.r_[1/np.sqrt(res),1.];bst=None
                    for q,kf in [(q,kf) for kf in KFL for q in range(len(NFS))]:
                        cF,eF,vF=[a[n] for a in fl[q][1:]];d_=diagonal(form_err(vF,eF,ra,ep,kf*Tf,ep2,Tf=Tf,h=(h1,h2),gf=gf,kq=kq,cr=cr,sn=min(1.,th[n+1]),comm=KM>0),sc_);v=(d_[:5]/res).max()
                        if bst is None or v<bst[0]: bst=(v,q,kf,d_)
                        if v<PRM: break
                    return bst
                res=np.r_[np.full(3,ETA*nu/rb**2),[min(C0,ETA*nu/rb**2/(g1*h_*h_)) for h_ in (h1,h2)]];_,q,kf,dg=choose(res);dg=dg+fun_
            if two: T1,T2=s.best2(Cp-np.diag(np.repeat(dg,H)),price,H,cap,sm,h1,h2,rb,tp)
            me=lambda P:np.linalg.eigvalsh(P/np.sqrt(np.einsum('nii,njj->nij',abs(P),abs(P))))[:,0].min()
            if not two and KM and ra<30:                                                     # a cell with little room (near the wall, where the strain is largest): the penalty with the largest smallest eigenvalue
                q_=me(dgm(T1,T2))
                if q_<.15:
                    for c_ in (.2,.3,.4,.5,.6,.7):
                        t_=np.where(hk<=K1n,c_*cap,0.);v_=me(dgm(t_,t_))
                        if v_>q_: q_,T1,T2=v_,t_,t_
            if RIG:                                                                          # once more with the coefficients that are really there
                C1=dgm(T1,T2);m1=me(C1);res1=.3*np.maximum(np.einsum('nii->ni',C1).min(0).reshape(6,H).min(1)[:5],1e-3*res);o=(dg,q,kf,res);_,q,kf,dg=choose(np.minimum(res,res1));dg=dg+fun_
                if me(dgm(T1,T2))<m1: dg,q,kf,res=o
                else: res=np.minimum(res,res1)
                BF=fl[q][0];cF,eF,vF=[a[n] for a in fl[q][1:]];KF=kf*Tf;s.kf=max(s.kf,kf);q_=np.array([(dg[:3]/res[:3]).max(),(dg[3:5]/res[3:]).max(),dg[5],eF.max()]);dp=price(T1,T2);s.pen[round(ra,9),round(th[n],9)]=(Tf,T1,T2,Tp)
                if q_[1]>s.price[1]: s.pw=wh
                s.price=np.maximum(s.price,q_);wt=np.r_[1.,np.full(cF.shape[1]-1,2**.5)];ac=abs(cF);p_f=np.arange(cF.shape[-1])
                g3=np.array([-.95,0,.95]);r3,t3,b3=poly(n,g3,g3,BF);C3,P3=cform(m_,r3,t3,b3,maps=True);C3[:,:,:H][:,:,:,:,:H]+=phipen(P3,9).reshape(9,6,H,6,H);C3=C3.reshape(9,6*N,6*N);C3[:,np.arange(6*N),np.arange(6*N)]+=np.pad(dp,((0,0),(0,N-H))).ravel()-np.repeat(dg,N);C3=tocart(C3,cart(t3)) if CART else C3;k3=np.r_[np.arange(5*N),5*N+np.arange(H)];scal=lambda d:np.array([[d[(k3//N==f)&((k3%N==0)==st)].max(initial=0.) for f in range(6)] for st in (True,False)]);C3=C3[:,k3][:,:,k3];d3=abs(np.einsum('nii->ni',C3)).max(0);C3=C3/np.sqrt(d3[:,None]*d3);ecm=max(min(ECM,.03*np.linalg.eigvalsh(C3)[:,0].min()),1e-13);d3=scal(1/np.sqrt(d3))       # scales (largest of each field) ; wanted error of the interpolation: small compared with the smallest eigenvalue
            else: dp=price(T1,T2);s.pen[round(ra,9),round(th[n],9)]=(Tf,T1,T2,Tp);d3=np.ones((2,6))
            s.t8=np.r_[1/np.maximum(d3.max(0),1e-300),np.sqrt(Tf) if Tf else 1.,np.sqrt(2*s.fun.beta.max()) if s.fun is not None else 1.];fp=None;ext=np.zeros(0,int)
            if s.fun is not None and x0<s.fun.b:                                               # the densities of the functionals, replaced by polynomials of degree NM-1 on the cell
                g=leggauss(NM)[0];Hx=H if CART else max(H,min(N,s.fun.H));L=s.fun(np.repeat(rat(g),NM),np.tile(th[n]+h2*(g+1)/2,NM),Hx).reshape(NM,NM,6,Hx,s.nfun)[:,:,0];ext=extra(L,H,s.fun.beta,rb*rb*h1*h2);L=L[:,:,np.r_[np.arange(H),ext]]          # ext: harmonics of the functionals above K1 ; they are eliminated at each point like the fields
                def fp(rr,tt,box): return np.einsum('qi,sj,ijaf->qsaf',lagr(NM,box[0]+(box[1]-box[0])*(gq3+1)/2),lagr(NM,box[2]+(box[3]-box[2])*(gq3+1)/2),L,optimize=True).reshape(-1,L.shape[2],s.nfun)
                FC=(tab('l',NM)@L.reshape(NM*NM,-1)).reshape(NM,NM,L.shape[2],-1);FC=np.sqrt((FC**2).sum(2)).max(2)                       # sizes of the Legendre coefficients
            low=(np.arange(6)[:,None]*N+np.arange(H)).ravel();keep=np.concatenate([(np.arange(5)[:,None]*N+np.arange(N)).ravel(),5*N+np.arange(H)]) if N>H else np.arange(6*N);pos=np.searchsorted(keep,np.r_[low,ext,2*N+ext]);M_=len(keep);I_=np.eye(M_);bl=max(1,int(3e6/M_**2));boxes=[(-1.,1.,-1.,1.)];done=Sums(s,fp,Tf*(1+kq));s.tm[0]+=time.time()-t0;mp=lambda g,u,v:u+(v-u)*(g+1)/2
            while boxes:
                a0,a1,c0,c1=box=boxes.pop();t0=time.time();room=len(boxes)+len(done)<MXB;split=lambda q:[(a0,(a0+a1)/2,c0,c1),((a0+a1)/2,a1,c0,c1)] if q==0 else [(a0,a1,c0,(c0+c1)/2),(a0,a1,(c0+c1)/2,c1)];nc_=NCS[0]
                if RIG:                                                                      # majorants of C~ on Bernstein ellipses, without the scales
                    lb=[(a1-a0)/2,(c1-c0)/2];mj=[]
                    for R_ in RHB:
                        ec=epsbound(x0+h1*(a0+1)/2,x0+h1*(a1+1)/2,h1/2*lb[0]*.5*(R_-1/R_))
                        if CART: ta,tb=th[n]+h2*(c0+1)/2,th[n]+h2*(c1+1)/2;im=h2/2*lb[1]*.5*(R_-1/R_);sn_=1. if ta<np.pi/2<tb else max(np.sin(ta),np.sin(tb));Ma=cartabs(1.,sn_),cartabs(np.cosh(im),min(np.cosh(im),sn_*np.cosh(im)+np.sinh(im)+h2/2*lb[1]*(.5*(R_+1/R_)-1)))
                        v_=[];gr=grow(a0,a1,R_),grow(c0,c1,R_)
                        for g1_,g2_,e_ in ((gr[0],1.,ec),(1.,gr[1],eb)):
                            fa=np.einsum('fcij,i,j->fc',ac,g1_**p_f,g2_**p_f)*wt;fv=lambda f,**k:form_val(f,e_[-1],z30((e_[0],e_[1],0.,e_[2])),z30((e_[3],e_[4],0.,e_[5])) if two else None,Tf=Tf,h=(h1,h2),gf=gf,cr=cr,comm=KM>0,**k)
                            Vf,V0=fv(fa.sum(1)+eF),fv(fa[:,0]+eF);v_.append((fv(fa[:,0]+eF,DN=0.)+Vf-V0,Vf-V0,Vf))
                            if CART: v_[-1]=tuple(Ma[len(v_)-1].T@q@Ma[len(v_)-1] for q in v_[-1])                 # blocks steady-steady (no d_t), steady-oscillating (at least one oscillating factor), oscillating-oscillating
                        mj.append((R_,v_,gr,Ma if CART else None))
                    def nv(v,d): """norm of the block matrix scaled with d = (steady, oscillating) scales of the fields"""; A=v[0]*d[0][:,None]*d[0];B=v[1]*d[0][:,None]*d[1];return fro(np.block([[A,B],[B.T,v[2]*d[1][:,None]*d[1]]])) if N>1 else fro(A)
                    def interr(nc_,d):
                        """error (rho, theta) of the interpolation of the scaled matrix from nc x nc Gauss points"""
                        L=tab('L',nc_);b=[min(2*R_**-(nc_-1.)/(R_-1)*nv(v_[q],d) for R_,v_,_,_ in mj) for q in (0,1)];return (1+L)*b[0],L*(1+L)*b[1]
                    for nc_ in NCS:
                        e_=interr(nc_,d3)
                        if sum(e_)<ecm: break
                    if sum(e_)>=ecm and room: boxes+=split(0 if e_[0]>e_[1] else 1);continue
                # the form with all harmonics |k| <= KM at NC x NC points of the box
                gc=leggauss(nc_)[0];rr,tt,b=poly(n,mp(gc,a0,a1),mp(gc,c0,c1),BF);nn=len(rr);C,PM=cform(m_,rr,tt,b,maps=True)
                if KM==0: dk=np.array([1.]);a_s=np.zeros(0)
                elif RIG: r_=rat(np.array([a0,a1]));dH=dg[:3].max();M_t,rm=s.tailmax(cF,box,x0,h1);p1,p2,dk=tailk.tail(M_t,m_.KM,rm,dH*r_[1]**2,dg[3:5].max());a_s=(p1/rm**2).max(1)
                else: p1,p2,dk=tailk.tail(tailk.maxima(b,m_.ph),m_.KM,rr);a_s=(p1/rr**2).max(1)
                if dk.min()<s.tmin: s.tmin=dk.min();s.tw=wh
                assert N==H or m_.tau[H:].max()==0 or abs(np.array(eps(rr,tt)[1:])).max()==0
                for l in range(1,KB+1 if KM else 1):
                    top=np.where(m_.k>m_.KM-l)[0];a_=a_s[l-1]*np.ones((nn,1));b_=p2[l-1].max()*np.ones((nn,1));ix=lambda f,g:(slice(None),f,top,g,top);C[ix(0,0)]-=a_;C[ix(2,2)]-=a_;C[ix(1,1)]-=2*a_;C[ix(3,3)]-=2*a_+b_;C[ix(4,4)]-=2*a_+b_
                    for f,g,c in ((0,3,-1.),(2,3,1.),(1,4,-2.)): C[ix(f,g)]-=c*a_;C[ix(g,f)]-=c*a_
                C=C.reshape(nn,6*N,6*N);C[np.ix_(np.arange(nn),low,low)]+=phipen(PM,nn);C[:,low,low]+=dp.ravel();C[:,np.arange(6*N),np.arange(6*N)]-=np.repeat(dg,N);Q0=PM[0][:,:H][:,:,:,:H].copy();Dp=Q0[0,:,5].copy();Q0[:,:,5]=0;del PM
                if CART: M_c=cart(tt);C=tocart(C,M_c)
                if M_<6*N: C=C[:,keep][:,:,keep]                                             # psi of the harmonics above K1 does not occur
                d=1/np.sqrt(abs(np.einsum('nii->ni',C)).max(0));C=C*d[:,None]*d;cN=nn**.5
                if RIG: d6=scal(d);eC=sum(interr(nc_,d6))+1e-13*nv(mj[0][1][0],d6);                     # (last term: rounding in the values of C~ , less than 900 u)
                if RIG:s.eC=max(s.eC,eC);C[:,np.arange(M_),np.arange(M_)]-=eC
                Cf=C.reshape(nn,-1);del C
                if RIG: nC=nrm((tab('l',nc_)@Cf).reshape(-1,M_,M_)).reshape(nc_,nc_)
                s.tm[1]+=time.time()-t0;t0=time.time();dl=d[pos];LQC=tab('q',nc_)
                for ny in NYS:
                    Yn=np.linalg.inv((tab('y',ny,nc_)@Cf).reshape(-1,M_,M_));Yn=.5*(Yn+Yn.transpose(0,2,1));cin=nrm(Yn).max();posd=np.linalg.eigvalsh(Yn[len(Yn)//2])[0]>0;Yf=Yn.reshape(len(Yn),-1);Z=np.empty((NQ3*NQ3,len(pos),len(pos)));rho=0.;s.npt+=NQ3**2;LQY=tab('q',ny)
                    if RIG:                                                                  # 1 - C~ Y: distance from polynomials of degree d
                        nY=nrm((tab('l',ny)@Yf).reshape(-1,M_,M_)).reshape(ny,ny);ed=np.arange(8,min(NQ3,nc_+ny-1));p_=np.arange(nc_);q_=np.arange(ny);epd=np.full(len(ed),1e300)
                        for R_ in RHB: epd=np.minimum(epd,2*R_**-ed.astype(float)/(R_-1)*((nC.sum(1)@R_**p_)*(nY.sum(1)@R_**q_)+3.9*(nC.sum(0)@R_**p_)*(nY.sum(0)@R_**q_)))
                        if nc_+ny-2<=NQ3-1: epd[-1]=0.
                    for a in range(0,NQ3*NQ3,bl):
                        Yq=(LQY[a:a+bl]@Yf).reshape(-1,M_,M_);R=I_-np.matmul((LQC[a:a+bl]@Cf).reshape(-1,M_,M_),Yq);rho=max(rho,nrm(R).max())
                        if RIG: cin=max(cin,nrm(Yq).max());rs=float((KD[ed]**2*(rho+1e-12*cin)+(1+KD[ed]**2)*epd).min());kap=rs**2*KD[ny-1]**2*cin/(1-rs) if rs<1 else 1e300
                        else: rs=2*rho;kap=rs**2*2*cin/(1-rs) if rs<1 else 1e300
                        if kap>KAPM or not posd: break
                        Yl=Yq[:,:,pos];z=np.matmul(Yl.transpose(0,2,1),R[:,:,pos]);Z[a:a+bl]=Yq[:,pos][:,:,pos]+.5*(z+z.transpose(0,2,1))
                    if kap<KAPM and posd: break
                    if not posd: kap=1e300;break
                s.tm[2]+=time.time()-t0
                if DBG: print('  box',np.round(box,3),'NC',nc_,'ny',ny,'eC %.1e ecm %.1e rho %.1e sup|R| %.1e cin %.1e kap %.1e'%(eC,ecm,rho,rs,cin,kap),flush=True)
                if kap>KAPM and room:                                                       # across the direction in which the polynomials of C~^{-1} converge more slowly
                    if RIG: boxes+=split(0 if nY[-2:].sum()>nY[:,-2:].sum() else 1)
                    else: q=Cf.reshape(nc_,nc_,-1);boxes+=split(0 if abs(q[-1]-q[0]).max()>abs(q[:,-1]-q[:,0]).max() else 1)
                    continue
                if rho>s.rho: s.rho=rho;s.wr=wh
                eg=np.zeros((8,8))
                if RIG:                                                                      # error of the Gauss rules, entry by entry ; classes of entries: the six fields, phi, the functionals
                    kap+=1e-11*cin;D6=scal(d).max(0)
                    if CART:                                                                 # |error of int p_i p_j Z_fg| <= (e_f e_g)^{1/2} (Trefethen, Approximation Theory, Theorem 19.3) ; Z = M D Z' D M^T , |Z'| bounded on the ellipses
                        E1=[]
                        for R_,_,gm_,Mx in mj:
                            e1=np.zeros(8)
                            for q,(P,P_) in enumerate(((R_**q_[:,None]*np.ones(ny),R_**p_[:,None]*np.ones(nc_)),(R_**q_*np.ones((ny,1)),R_**p_*np.ones((nc_,1))))):
                                m0=2*(nY*P).sum()+(nY*P).sum()**2*(nC*P_).sum();g=gm_[q];us=np.einsum('fcij,c,i->f' if q==0 else 'fcij,c,j->f',ac[:2],wt,g**p_f)+eF[:2];MD=(Mx[q]*D6).sum(1);ph_=us[1]*MD[3]+us[0]*MD[4];e1+=(64/15)*R_**-(2.*NQ3)/(1-R_**-2.)*lb[0]*lb[1]*m0*(2*sd+7)**2*g**(2*(sd+2))*np.r_[MD**2,ph_**2,(0. if fp is None else (np.einsum('ij,i->' if q==0 else 'ij,j->',FC,g**np.arange(NM))*(MD[0]+MD[2]))**2*h1*h2/(2*sd+7)**2/g**(2*(sd+2)))]
                            E1.append(np.sqrt(np.nan_to_num(e1,nan=1e300,posinf=1e300)))
                        E1=np.array(E1);eg=(E1[:,:,None]*E1[:,None]).min(0)                  # for each pair of entries the best ellipse
                    else:                                                                    # all integrands are polynomials: products of Legendre series.  A product of formal degree < 2 NQ3 is integrated exactly, the error for the others is at most 4 (per unit of the product of the coefficients)
                        for q in (0,1):
                            y_=nY.sum(1-q);z_=np.convolve(np.convolve(y_,y_),nC.sum(1-q));z_[:ny]+=2*y_;z_[0]+=kap;u_,v_=(a0,a1) if q==0 else (c0,c1);sub_=lambda F:F if u_==-1 and v_==1 else F@abs(np.linalg.inv(legvander(leggauss(len(F))[0],len(F)-1))@legvander(u_+(v_-u_)*(leggauss(len(F))[0]+1)/2,len(F)-1)).T
                            us=np.einsum('fcij,c->fi' if q==0 else 'fcij,c->fj',ac[:2],wt);us[:,0]+=eF[:2];pr_=[np.r_[np.zeros(sd+2),(2*sd+7)*v] for v in D6]+[np.r_[np.zeros(sd+2),(2*sd+7)*sub_(us[1]*D6[3]+us[0]*D6[4])],np.zeros(1) if fp is None else sub_(FC.sum(1-q))*(D6[0]+D6[2])*np.sqrt(h1*h2)];eg+=2*lb[0]*lb[1]*np.array([[np.convolve(np.convolve(A_,B__),z_)[2*NQ3:].sum() for A_ in pr_] for B__ in pr_])
                    if room and Tf:                                                         # the error of the Gauss rule of phi (times the penalty) must stay below EGM: smaller boxes
                        n8_=np.r_[np.array(s.nv)*H,(QF+1)**2*H,s.nfun if fp is not None else 0]
                        if Tf*((eg*np.sqrt(np.outer(n8_,n8_)))@s.t8)[6]/s.t8[6]>EGM: boxes+=split(0 if nY[-2:].sum()>nY[:,-2:].sum() else 1);continue
                    s.eQ=max(s.eQ,(np.diag(eg)[:6]/D6**2).max())
                s.kap=max(s.kap,kap);s.sR=max(s.sR,rs);s.cin=max(s.cin,cin);s.nch[nc_,ny]=s.nch.get((nc_,ny),0)+1
                if rs>=1 or not posd: s.bad+=1;raise RuntimeError('C~ is not positive at r=%.6g th=%.6g box %s'%(ra,th[n],box))
                Z[:,np.arange(len(pos)),np.arange(len(pos))]+=kap;Z*=dl[:,None]*dl;zx=None
                if len(ext): X_=len(ext);z=Z[:,:,6*H:6*H+X_]+Z[:,:,6*H+X_:];zx=z[:,:6*H],z[:,6*H:6*H+X_]+z[:,6*H+X_:];Z=Z[:,:6*H,:6*H]
                gx,gt=mp(gq3,a0,a1),mp(gq3,c0,c1);Z=tocart(Z,cart(np.tile(th[n]+h2*(gt+1)/2,NQ3)).transpose(0,2,1)) if CART else Z;done.append((Z.reshape(-1,6,H,6,H),(LQC@Q0.reshape(nn,-1)).reshape(-1,H,6*H),X.at(gx)*np.sqrt(wq3*h1*(a1-a0)/4),Y.at(gt)*np.sqrt(wq3*h2*(c1-c0)/4),np.repeat(rat(gx),NQ3),np.tile(th[n]+h2*(gt+1)/2,NQ3),np.outer(np.sqrt(wq3*h1*(a1-a0)/4),np.sqrt(wq3*h2*(c1-c0)/4)).ravel(),box,eg,zx))
            s.nbox[len(done)]=s.nbox.get(len(done),0)+1;t0=time.time();s.cell=(ra,rb,th[n],th[n+1]);out.append(s.finish(done,Dp,h1,h2,Tf*(1+kq),T1,T2,Tp,fp));s.tm[3]+=time.time()-t0
            if CD:
                st={k:getattr(s,k) for k in S_K};np.save(fc_+'.tmp.npy',dict(F=out[-1],st=st,pen={k:v for k,v in s.pen.items() if k==(round(ra,9),round(th[n],9))}));os.replace(fc_+'.tmp.npy',fc_)
                for k,v in keep_.items(): setattr(s,k,v)
                s.join(st)
        return out
    def best2(s,C,price,H,cap,sm,h1,h2,rb,tp):
        """the two penalties for r > RAL (cells may be strongly anisotropic), searched as in cell2.py"""
        sd=s.s;g1,g0=gq(sd+1)**2,gq(sd)**2;cd=np.einsum('nii->ni',C).reshape(-1,6,H)[:,:3].min((0,2));best=-9e9;m1,m2=min(cd[0]/(g1*h1*h1),cd[1]/(g0*h2*h2)),min(cd[2]/(g1*h2*h2),cd[1]/(g0*h1*h1));un=nu*(1-ETA)/rb**2;L=[]
        for g_,mm in ((g1*h1*h1+g0*h2*h2,m1),(g1*h2*h2+g0*h1*h1,m2)): L.append([0]+[c*un/g_ for c in (.1,.2,.35,.5,.7,.9)]+[c*mm for c in (.02,.05,.1,.2,.35,.5,.7)])
        dq=np.repeat([un]*3+[max(sm,.05*cap)]*2+[tp],H);o=(np.zeros(H),np.zeros(H))
        for u in L[0]:
            for v in L[1]:
                if u*g0*h2*h2+v*g0*h1*h1>=.9*cd[1]: continue
                T=np.full(H,u),np.full(H,v);Pn=C+np.diag(price(*T).ravel());sp_=1/np.sqrt(abs(np.einsum('nii->ni',Pn)));ev,Q=np.linalg.eigh(Pn*sp_[:,:,None]*sp_[:,None]);q=ev[:,0].min()
                if q>0: Q=Q*(sp_*np.sqrt(dq))[:,:,None]/np.sqrt(ev)[:,None];q=1/np.linalg.norm(Q,2,(1,2)).max()**2
                if q>best: best=q;o=T
        return o
    def finish(s,done,Dp,h1,h2,Tf,T1,T2,Tp,fp=None):
        """from the values of (an upper bound of) C~^{-1} at the points of the Gauss rules to the condensed matrix of the cell (Lemma 2 of 909), in double-double arithmetic ; fp(rr,tt,box): densities of the functionals.
        Rounding: the sums over the Gauss points are double precision: |error_ij| <= g (D_i D_j)^{1/2} , g = 4 (n+50) u for n points, for all entries of the joint Gram matrix of the moments, of phi and of the functionals ; this is covered by a shift of its diagonal.  After that see shift().  s.cell = (ra, rb, t0, t1): the exact cell"""
        sd,H=s.s,s.H;N=s.off[-1];nf=(QF+1)**2;g1,g0=gq(sd+1)**2,gq(sd)**2;Gm,Gf,Gx,Nff,GP,GF,nF=done.Gm,done.Gf,done.Gx,done.Nff,done.GP,done.GF,done.nF;NH=N*H;ar=np.arange
        n8=np.r_[np.array(s.nv)*H,nf*H,nF];t8=s.t8;eg=(done.eg*np.sqrt(np.outer(n8,n8))@t8)/t8                      # sum |E_ij||x_i||x_j| <= sum_i D_f(i) x_i^2 , D_f = sum_g B_fg (n_f n_g)^(1/2) t_g/t_f , B_fg >= |E_ij| , any t > 0
        s.eF=np.maximum(s.eF,[(eg[:6]*t8[:6]**2).max(),Tf*eg[6],eg[7]*t8[7]**2])
        for f in range(6):
            for g in range(f+1,6): Gm[s.off[g]:s.off[g+1],:,s.off[f]:s.off[f+1]]=Gm[s.off[f]:s.off[f+1],:,s.off[g]:s.off[g+1]].transpose(2,3,0,1)
        dG=RND*4*(NH+(nf*H if Tf else 0)+nF)*(NQ3**2+50)*2.**-53;Gm=Gm.reshape(NH,NH);Gm=.5*(Gm+Gm.T);Gm[ar(NH),ar(NH)]=(Gm[ar(NH),ar(NH)]+np.repeat(np.repeat(eg[:6],s.nv),H))*(1+dG);d=2.**np.round(-.5*np.log2(np.diag(Gm)));Gm*=d[:,None]*d;Pk=np.diag(np.linalg.inv(Gm)).copy() if NH<3000 else np.full(NH,1e13);Lc=chol(DD(Gm))[0];del Gm
        T=tmapD(sd,*s.cell);IH=np.eye(H);TH=DD((T.h[:,None,:,None]*IH[None,:,None]).reshape(NH,s.nd*H),(T.l[:,None,:,None]*IH[None,:,None]).reshape(NH,s.nd*H));nd_=s.nd*H;Yy=trsm(Lc,DD(np.c_[TH.h,GP]*d[:,None],np.c_[TH.l,0*GP]*d[:,None]));F=syrk(Yy);Da=np.diag(F.h).copy();Db=np.zeros(len(F));Db[:nd_]=2**-101.*nd_*((abs(TH.h)*d[:,None]).T@np.sqrt(2*abs(Pk)+1e-300))**2          # Da: sizes of the terms of the diagonal ; Db: effect of the errors of TH (relative 2^-104 , |F_ij| <= q_i q_j)
        if nF: F[nd_:,nd_:]=F[nd_:,nd_:]-(Nff+np.diag(eg[7]+dG*np.diag(Nff)));Da[nd_:]+=np.diag(Nff)
        if Tf:
            Yf=trsm(Lc,DD(Gx.reshape(NH,nf*H)*d[:,None]));Gf=Gf.reshape(nf*H,nf*H);Gf=.5*(Gf+Gf.T);Gf[ar(nf*H),ar(nf*H)]=(Gf[ar(nf*H),ar(nf*H)]+eg[6])*(1+dG);Sg=syrk(Yf,DD(Gf),-1.);Wf=gemm(Yf.T,Yy)
            if abs(Dp).max()>0:
                for i_ in range(QF+1):
                    for j_ in range(QF+1): r_=T[s.off[5]+i_*(sd+1)+j_];q=(i_*(QF+1)+j_)*H;K_=DD(Dp[:,None,:]*np.ones((1,s.nd,1)))*DD(r_.h[None,:,None],r_.l[None,:,None]);Wf[q:q+H,:nd_]=Wf[q:q+H,:nd_]+K_.reshape(H,nd_)
            if nF: Wf[:,nd_:]=Wf[:,nd_:]-GF
            Mf=DD(np.eye(nf*H))-Sg*Tf;Mf[ar(nf*H),ar(nf*H)]=Mf[ar(nf*H),ar(nf*H)]-shift(NH+nf*H)*(1+2*Tf*np.diag(Gf));Lm=chol(Mf)[0]
            if DBG or Lm is None: print('   Woodbury: smallest eigenvalue %.2e ; Tf %.3g ; Tf x (diagonal of the variance of phi) %.2e ; Tf x error of the Gauss rule %.2e, of all entries %s'%(np.linalg.eigvalsh(Mf.h)[0],Tf,Tf*np.diag(Gf).max(),Tf*eg[6],' '.join('%.1e'%v for v in eg)),flush=True)
            assert Lm is not None,'the penalty of phi is too large'
            W2=syrk(trsm(Lm,Wf))*Tf;F=F-W2;Da+=np.diag(W2.h)
        def sub(f,a,c): A,Cc=s.sets[f];return np.array([s.off[f]+i*Cc+j for i in range(a) for j in range(c)])
        def cor(ix,w):
            M=syrk(T[ix]);Mm=np.diag(M.h)
            for a in range(H): v=F[a:nd_:H,a:nd_:H]+M*float(w[a]);F.h[a:nd_:H,a:nd_:H]=v.h;F.l[a:nd_:H,a:nd_:H]=v.l;Db[a:nd_:H]+=1e-14*abs(w[a])*Mm*(M.shape[0]+2)                    # (the weights w are products of a few double numbers)
        m=sd+1;cor(sub(3,sd+2,m),-T1);cor(sub(4,m,sd+2),-T2);cor(sub(0,m,m),T1*g1*h1*h1);cor(sub(1,sd+2,sd),T1*g0*h2*h2);cor(sub(1,sd,sd+2),T2*g0*h1*h1);cor(sub(2,m,m),T2*g1*h2*h2);cor(sub(5,m,m),-Tp);cor(sub(3,sd,m),Tp*g0*h1*h1);cor(sub(4,m,sd),Tp*g0*h2*h2)
        i=ar(len(F));F[i,i]=F[i,i]-(shift(NH+nd_)*Da+RND*Db)
        if s.nf>nF: F=F.pad(((0,s.nf-nF),)*2)                                                  # room for the functionals (if there are none here) and for the slots of schur
        return schur(F,m*m*H)
RND=float(os.environ.get('RND','1' if RIG else '0'))
def shift(n):
    """relative shift of the diagonal that covers all rounding errors of a matrix product, a Cholesky factorisation or a triangular solution with sums of at most n terms, for n x n matrices, in double-double arithmetic (ddla.c: every accumulation has an error of at most 8 u^2 times the sizes of its terms):
    |error_ij| <= 16 (n+2) u^2 (D_i D_j)^{1/2} , so  error >= - 16 (n+2) n u^2 diag(D) ; a factor 4 to spare"""
    return RND*64*(n+2.)**2*2.**-106
def rowmax(A,d,b=256):
    """max_j |A_ij| d_i d_j , in blocks of rows (little memory)"""
    return np.concatenate([np.abs(A[i:i+b]*d).max(1)*d[i:i+b] for i in range(0,len(A),b)])
def equil(A,it=12):
    """scaling d > 0 with |A_ij| d_i d_j <= 1 and rows of size about 1 (A may be indefinite, with diagonal entries next to 0 ; d = 1 for rows that vanish)"""
    d=np.ones(len(A))
    for _ in range(it): q=rowmax(A,d);d/=np.sqrt(np.where(q>0,q,1.))
    return d/np.sqrt(max(1.,rowmax(A,d).max()*(1+1e-12)))
def sizes(A): d=equil(A);return np.where(rowmax(A,d)>0,d**-2.,0.)*(1+1e-12)                    # D with |A_ij| <= (D_i D_j)^{1/2} , for any symmetric matrix
def schur(F,n,CE=None):
    """Eliminates the first n unknowns: a lower bound of the exact Schur complement.  The computed factorisation is the exact one of F + E with |E_ij| <= g (D_i D_j)^{1/2} , D = sizes of the terms (|F_ij| <= (D_i D_j)^{1/2}), so it is enough to shift the diagonal by  n g D  before and after.
    If the block is not positive, squares are added for (approximate) negative directions v:  - (v.x)^2 = min_s [ s^2 - 2 s (v.x) ] , for any vector v ;  the numbers s are carried along in the last CE.nslot unknowns, so all pivots are positive."""
    N=len(F);i=np.arange(n);D=sizes(F.h);dl=shift(N);d=2.**np.round(-.5*np.log2(np.where(D[:n]>0,D[:n],1.)));A=DD(F.h[:n,:n]*d[:,None]*d,F.l[:n,:n]*d[:,None]*d);Bk=DD(F.h[:n,n:]*d[:,None],F.l[:n,n:]*d[:,None]);A[i,i]=A[i,i]-dl*np.maximum(D[:n]*d*d,.5)
    L=chol(A,0)[0]
    if L is None:                                                                             # approximate negative directions v_q (scaled, double precision): their squares are added, exactly
        if CE is None or not CE.nslot:
            if DBG: ev,Q=np.linalg.eigh(A.h);log('     schur(%d of %d): smallest eigenvalues (scaled) %s ; largest components of the first: %s'%(n,N,' '.join('%.2e'%v for v in ev[:6]),' '.join('%d:%.2f(%.1e)'%(j,Q[j,0],D[j]) for j in np.argsort(-abs(Q[:,0]))[:10])))
            raise RuntimeError('a pivot is not positive')
        for thr in (1e-14,1e-12,1e-10,1e-8,1e-6):
            ev,Q=sl.eigh(.5*(A.h+A.h.T),subset_by_value=(-np.inf,thr),driver='evr');q=len(ev)
            if DBG: log('     schur(%d of %d), threshold %.0e: %d eigenvalues %s'%(n,N,thr,q,' '.join('%.1e'%v for v in ev[:30])))
            if CE.used+q>CE.nslot: raise RuntimeError('no slots left: %d negative directions'%q)
            V=DD(Q*np.sqrt(np.maximum(-2*ev,1e-2)));A2=A+syrk(V.T);A2[i,i]=A2[i,i]-dl*(V.h**2).sum(1);L=chol(A2,0)[0]
            if L is not None: break
        if L is None: raise RuntimeError('negative directions not found')
        k=N-n-CE.nslot+CE.used+np.arange(q);Bk[:,k]=Bk[:,k]-V;CE.used+=q
    Y=trsm(L,Bk);S=syrk(Y,F[n:,n:],-1.);i=np.arange(N-n);S[i,i]=S[i,i]-dl*(D[n:]+(Y.h*Y.h).sum(0));return S
def drop(F,n):
    """The first n unknowns have a negative definite block G.  By the additivity of the inertia the number of negative eigenvalues of F is n plus that of the Schur complement S - W^T G^{-1} W .  A lower bound of the latter: F with the opposite sign and all shifts reversed."""
    N=len(F);i=np.arange(n);D=sizes(F.h);dl=shift(N);d=2.**np.round(-.5*np.log2(D[:n]));A=DD(-F.h[:n,:n]*d[:,None]*d,-F.l[:n,:n]*d[:,None]*d);A0=A.copy();A0[i,i]=A0[i,i]-dl*D[:n]*d*d;assert chol(A0,0)[0] is not None,'the block is not negative definite'
    A[i,i]=A[i,i]+dl*D[:n]*d*d;Y=trsm(chol(A,0)[0],DD(F.h[:n,n:]*d[:,None],F.l[:n,n:]*d[:,None]));S=syrk(Y,F[n:,n:],1.);i=np.arange(N-n);S[i,i]=S[i,i]-dl*(D[n:]+(Y.h*Y.h).sum(0));return S
def congr(S,P,eP=0.):
    """P^T S P , with the rounding errors ; the entries of P may have the relative error eP: entrywise bound E, and  2 E_ij |x_i||x_j| <= E_ij ( x_i^2 w_j/w_i + x_j^2 w_i/w_j )"""
    R=gemm(P.T,gemm(S,P));A=abs(P.h);E=RND*(64*(len(S)+4)*2.**-106+3*eP)*(A.T@abs(S.h)@A);w=equil(E,2);i=np.arange(len(R));R[i,i]=R[i,i]-(E@w)/w;return R
def _bd(M,Hn,nb):
    """block_diag(M x 1_Hn , 1_nb)"""
    I=np.eye(Hn);h,l=[sl.block_diag(np.kron(v,I),np.eye(nb)*(q==0)) for q,v in enumerate((M.h,M.l))];return DD(h,l)
def refine3(S,Hn,g0,g1,m,nb):
    """cell2.refine with the rounding errors"""
    if len(g0)==len(g1): return S
    nc=len(g0)-1;nf=len(g1)-1;P=np.zeros((2*m*nc+nc+1,2*m*nf+nf+1),np.longdouble)
    for n in range(nc):
        i0=int(np.argmin(abs(g1-g0[n])));i1=int(np.argmin(abs(g1-g0[n+1])));R_=restrictL(m,(g0[n],g0[n+1]),[(g1[q],g1[q+1]) for q in range(i0,i1)]);cA=np.concatenate([2*m*q+np.arange(m) for q in range(i0,i1)]);P[np.ix_(2*m*n+np.arange(m),cA)]=R_;P[np.ix_(2*m*n+m+np.arange(m),cA+m)]=R_;P[2*m*nc+n,2*m*nf+i0]=1;P[2*m*nc+n+1,2*m*nf+i1]=1
    return congr(S,_bd(DD.of(P),Hn,nb),EPL)
EPL=2.**-56                                                                                    # relative errors of restrictL (long double precision, about 100 operations)
def assemble3(CE,ra,th,LI,LO,cells):
    """cell2.assemble for given cells, with the rounding errors"""
    m=CE.s+1;nc=len(th)-1;H=2*K1F(ra)+1;hk=np.array([0]+[k for k in range(1,K1F(ra)+1) for _ in (0,1)]);od=hk%2==1;nL=2*m*(len(LI)-1)+len(LI);nR=2*m*(len(LO)-1)+len(LO);nY=2*m*(nc+1);N=nY+nL+nR;nB=CE.nf;K=DD(np.zeros((N*H+nB,N*H+nB)));Ab=np.zeros(N*H+nB)
    def edge(line,off,a,b):
        i0=int(np.argmin(abs(line-a)));i1=int(np.argmin(abs(line-b)));nseg=len(line)-1;R=restrictL(m,(a,b),[(line[q],line[q+1]) for q in range(i0,i1)]) if i1>i0+1 else np.eye(m,dtype=np.longdouble);cA=np.concatenate([off+2*m*q+np.arange(m) for q in range(i0,i1)]);return R,cA,cA+m,off+2*m*nseg+i0,off+2*m*nseg+i1
    for n in range(nc):
        Ra,a0,d0,cmm,cmp_=edge(LI,nY,th[n],th[n+1]);Rb,a1,d1,cpm,cpp=edge(LO,nY+nL,th[n],th[n+1]);b0=2*m*n+np.arange(m);b1=2*m*(n+1)+np.arange(m);cols=np.concatenate([a0,d0,a1,d1,b0,b0+m,b1,b1+m,[cmm,cmp_,cpm,cpp]]);F=cells[n]
        if Ra.shape[1]+Rb.shape[1]>2*m: Tm=np.zeros((8*m+4,2*Ra.shape[1]+2*Rb.shape[1]+4*m+4),np.longdouble);r_=c_=0
        else: Tm=None
        if Tm is not None:
            for M in (Ra,Ra,Rb,Rb,np.eye(4*m),np.eye(4)): Tm[r_:r_+M.shape[0],c_:c_+M.shape[1]]=M;r_+=M.shape[0];c_+=M.shape[1]
            F=congr(F,_bd(DD.of(Tm),H,nB),EPL)
        ix=np.r_[(cols[:,None]*H+np.arange(H)).ravel(),N*H+np.arange(nB)];I_=np.ix_(ix,ix);v=K[I_]+F;K.h[I_]=v.h;K.l[I_]=v.l;w=equil(F.h,2);Ab[ix]+=(abs(F.h)@w)/w                                      # (sums of at most 4 cells)
    i=np.arange(len(K));K[i,i]=K[i,i]-RND*64*2.**-106*Ab;keep=np.ones((N,H),bool);keep[np.ix_(np.arange(m),~od)]=False;keep[np.ix_(2*m*nc+np.arange(m),~od)]=False;keep[np.ix_(m+np.arange(m),od)]=False;keep[np.ix_(2*m*nc+m+np.arange(m),od)]=False
    for off,line in ((nY,LI),(nY+nL,LO)): c0=off+2*m*(len(line)-1);keep[c0,~od]=False;keep[c0+len(line)-1,~od]=False
    return K,keep.ravel(),(nY,nL,nR,H)
def compress(F,CE):
    """The matrix G of the slots that are in use, in the basis of its approximate eigenvectors.  Its positive directions are eliminated (positive pivots) ; the negative ones are eliminated as well and counted (drop), as long as they are clearly negative.  Their slots are free again."""
    ns,u=CE.nslot,CE.used
    if not u: return F
    i0=len(F)-ns;M=F.h[i0:i0+u,i0:i0+u];ds=equil(M);ev,Q=np.linalg.eigh(M*ds[:,None]*ds);a,b=np.where(ev>1e-9*u)[0],np.where(ev<-1e-6)[0];kp,kn=len(a),len(b);k=kp+kn
    if not k: return F
    o=np.r_[a,b,np.setdiff1d(np.arange(u),np.r_[a,b])].astype(int);P=np.eye(len(F));P[i0:i0+u,i0:i0+u]=Q[:,o]*ds[:,None];j=np.arange(i0,i0+u);R=F.copy();R[:,j]=gemm(F[:,j],DD(P[i0:i0+u,i0:i0+u]));R[j,:]=gemm(DD(P[i0:i0+u,i0:i0+u]).T,R[j,:]);i=np.arange(len(F));w=equil(R.h);A=abs(P[i0:i0+u,i0:i0+u]);E=np.zeros((len(F),u));E[:i0]=abs(F.h[:i0,j])@A;E[j]=A.T@abs(F.h[i0:i0+u,i0:i0+u])@A;E*=RND*64*(u+4)*2.**-106;sh=np.zeros(len(F));sh[:i0]=(E[:i0]@w[j])/w[:i0];sh[j]=(E[:i0].T@w[:i0])/w[j]+2*(E[j]@w[j])/w[j];R[i,i]=R[i,i]-sh          # congruence in the slots, with its rounding errors as in congr
    if DBG: log('     slots: %d in use ; eigenvalues %s'%(u,' '.join('%.1e'%v for v in ev)))
    if kp: p=np.r_[i0+np.arange(kp),np.arange(i0),i0+np.arange(kp,ns)];R=schur(R[p][:,p],kp,None)
    if kn: p=np.r_[i0+np.arange(kn),np.arange(i0),i0+np.arange(kn,ns-kp)];R=drop(R[p][:,p],kn);CE.count+=kn
    G=DD(np.zeros((len(R)+k,)*2));G[:len(R),:len(R)]=R;j=len(R)-(ns-u);assert abs(R.h[j:,:j]).max(initial=0.)==0 and np.allclose(R.h[j:,j:],np.eye(ns-u));q=np.arange(j,j+ns-u+k);G[q[:,None],q]=np.eye(len(q));CE.used=u-k;return G
def run3(CE,rk,thg,S0=None,get=None):
    """cell2.run (no net swirl, last line kept) with positive pivots only: the negative directions are moved to the slots.   get(j): cells of strip j"""
    m=CE.s+1;ns=len(rk)-1;t0=time.time();nB=CE.nf;lines=[max([thg[q] for q in (j-1,j) if 0<=q<ns],key=len) for j in range(ns+1)];S=None;Hs=[2*K1F(r)+1 for r in rk]
    if S0 is not None: S,g0,H0=S0;assert H0==Hs[0];lines[0]=max([g0,thg[0]],key=len);S=refine3(S,H0,g0,lines[0],m,nB)
    else: assert rk[0]<1.0001
    for j in range(ns):
        cells=get(j);th=thg[j];LI,LO=lines[j],th;K,fl,(nY,nL,nR,H)=assemble3(CE,rk[j],th,LI,LO,cells);del cells;N=nY+nL+nR;iB=np.arange(N*H,N*H+nB)
        if S is not None: ia=np.r_[nY*H+np.arange(nL*H),iB];I_=np.ix_(ia,ia);v=K[I_]+S;K.h[I_]=v.h;K.l[I_]=v.l;w=equil(S.h);K[ia,ia]=K[ia,ia]-RND*32*2.**-106*(abs(S.h)@w)/w
        else: iq=iB[nB-CE.nslot:];K[iq,iq]=K[iq,iq]+1.                                       # the slots:  + s^2
        iY=np.where(fl[:nY*H])[0];iL=nY*H+np.where(fl[nY*H:(nY+nL)*H])[0] if S is not None else np.zeros(0,int);iR=(nY+nL)*H+np.where(fl[(nY+nL)*H:])[0];ix=np.r_[iY,iL,iR,iB];F=K[np.ix_(ix,ix)];del K;nr=len(iR);n1=len(iY)+len(iL)
        # harmonics that the next strip does not carry end freely on this line
        Hn=Hs[j+1];ir=iR-(nY+nL)*H;fr=(ir%H)>=Hn;zz=np.diag(F.h)[n1:n1+nr]==0;keep=~(fr&zz);o=np.r_[np.arange(n1),n1+np.where(fr&keep)[0],n1+np.where(~fr)[0],np.arange(n1+nr,n1+nr+nB)];F=F[np.ix_(o,o)];u0=CE.count+CE.used;F=schur(F,len(iY),CE);F=schur(F,len(iL)+int((fr&keep).sum()),CE);u1=CE.used;F=compress(F,CE)
        iq=ir[~fr];d_,a_=iq//H,iq%H;S=DD(np.zeros((nR*Hn+nB,)*2));u=np.r_[d_*Hn+a_,nR*Hn+np.arange(nB)];S[np.ix_(u,u)]=F;fin=(S,th,Hn)
        if j<ns-1: S=refine3(S,Hn,th,lines[j+1],m,nB)                                         # pass to the finer grid of the next strip
        if j%8==7 or j==ns-1 or CE.count+CE.used!=u0: log('  r=%.2f  negative directions so far %d  (slots %d, now %d)  %.0fs'%(rk[j+1],CE.count+CE.used,u1,CE.used,time.time()-t0))
    return fin
def snap(r):
    """radii moved to the nearest edges of the master mesh of flowerr.py (cells of the master mesh that stick out of a strip would force the polynomials to be extrapolated)"""
    k=np.load(os.environ['MESH']);return k[np.array([int(np.argmin(abs(np.log(k/v)))) for v in np.atleast_1d(r)])]
def setup(sd,RA,RB,hf=1.):
    rk=np.unique(snap(radial(*snap([RA,RB]),hf)));thg=angular(rk,hf);CE=Cells3(sd);FN=os.environ.get('FUN')
    if FN: from flow9 import ModeFun9;CE.fun=ModeFun9(os.environ['MODES9'].split(','),FN,E_('BREL',.45),E_('BMARG',.029));CE.nfun=CE.fun.n
    CE.nslot=int(os.environ.get('NSLOT','48')) if FN else 0;CE.nf=CE.nfun+CE.nslot;return rk,thg,CE
if __name__=='__main__':
    # cells:  cell3.py cells s hfac DIR p/P    the strips j = p mod P are computed and stored ;   cell3.py run s hfac DIR    elimination.    env RA RB LOAD SAVE ; RR=r0,r1: only the strips that begin there (the number of harmonics KB, KM of the flow may differ)
    MODE,sd,hf,DIR=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),sys.argv[4];rk,thg,CE=setup(sd,E_('RA',1),E_('RB',48),hf);RA,RB=rk[0],rk[-1];ns=len(rk)-1;name=lambda j:'%s/c_%.6g.npz'%(DIR,rk[j])
    if MODE=='cells':
        p,P=[int(v) for v in sys.argv[5].split('/')];RR=[float(v) for v in os.environ.get('RR','0,1e99').split(',')];t0=time.time();log('strips %d, cells %d ; cells per strip %s'%(ns,sum(len(t)-1 for t in thg),' '.join(str(len(t)-1) for t in thg)))
        for j in range(ns-1,-1,-1) if os.environ.get('REV') else range(ns):
            if j%P!=p or os.path.exists(name(j)) or not RR[0]<=rk[j]<RR[1]: continue
            CE.reset();CE.tm[:]=0;t=time.time();c=CE.strip(rk[j],rk[j+1],thg[j],K1F(rk[j+1]) if j<ns-1 else 99);np.savez(name(j)+'.tmp.npz',c=np.array([v.h for v in c]),cl=np.array([v.l for v in c]),th=thg[j],ra=rk[j],rb=rk[j+1]);os.replace(name(j)+'.tmp.npz',name(j))
            log('r=%.4g H=%d cells %d: |R| %.1e , kappa %.1e , price/reserve %s (KF %g) , C %.1e , quadrature %.1e %.1e %.1e %.1e , boxes %s NC,ny %s , tail %.2f , bad %d ; %.0fs (%.0fs)'%(rk[j],CE.H,len(c),CE.sR,CE.kap,' '.join('%.1e'%v for v in CE.price),CE.kf,CE.eC,CE.eQ,*CE.eF,CE.nbox,CE.nch,CE.tmin,getattr(CE,'bad',0),time.time()-t,time.time()-t0))
        log('ALLDONE')
    if MODE=='final':
        # cell3.py final s hfac DIR "t1:w1,t2:w2" (as for final9.py):  LOAD = result of the last stage ; the two functionals of Lemma 6 for the region outside, the weights of the functionals, and the count
        from tail9 import corner;import tail17;bound=lambda R:tail17.bound(os.environ['WAKE9'],R)
        q=np.load(os.environ['LOAD']);S=DD(q['S'],q['Sl']);g=q['th'];R=float(q['r']);nB=int(q['nB']);ns_=int(q['nslot']);beta=(np.load(os.environ['BETA'])['beta'] if os.environ.get('BETA') else q['beta'])*(1-float(os.environ.get('KBE','1e-3')));N=len(S)-nB;m=sd+1;nc=len(g)-1;nF=nB-ns_;assert N==2*m*nc+nc+1 and int(q['H'])==1;CE.nslot=ns_;CE.used=int(q['neg']);CE.count=int(q['count']) if 'count' in q.files else 0;P=bound(R)
        for a in sys.argv[5].split(','): t,w=[float(v) for v in a.split(':')];n=int(abs(g*(np.sqrt(R) if t>3.2 else 1)-t).argmin());c=FT*w*corner(R,g[n],P);i=np.array([2*m*nc+n]);S[i,i]=S[i,i]+c;log('tail term %.3g psi^2 at theta = %.4g (theta sqrt(R) = %.3g)'%(c,g[n],g[n]*np.sqrt(R)))
        i=np.arange(N,N+nF);S[i,i]=S[i,i]-1/(2*beta);ok=np.r_[np.where(np.diag(S.h)[:N]!=0)[0],np.arange(N,N+nB)];B=schur(S[np.ix_(ok,ok)],len(ok)-nB,CE).d();d=1/np.sqrt(abs(np.diag(B)));w=np.linalg.eigvalsh(B*d[:,None]*d);neg=CE.count+int((w<1e-9).sum());log('R = %.6g: %d negative directions counted, %d in slots, %d functionals ; together with those of the last matrix (%d): %d (allowed: %d), eigenvalues next to 0: %s'%(R,CE.count,CE.used,nF,nB,neg,nF,' '.join('%.3g'%v for v in w[np.argsort(abs(w))[:5]])));log('CONDITION (A) '+('HOLDS' if neg<=nF else 'IS NOT PROVED: %d directions left'%(neg-nF)))
    if MODE=='run':
        S0=None;LD=os.environ.get('LOAD')
        if LD:
            q=np.load(LD);assert abs(q['r']-RA)<1e-9*RA;S0=DD(q['S'],q['Sl']);ad=CE.nslot-int(q['nslot']);CE.used=int(q['neg']);CE.count=int(q['count']) if 'count' in q.files else 0;assert ad>=0 and int(q['nB'])+ad==CE.nf
            if ad: S0=S0.pad(((0,ad),)*2);iq=np.arange(len(S0)-ad,len(S0));S0[iq,iq]=S0[iq,iq]+1.                 # more slots:  + s^2
            S0=(S0,q['th'],int(q['H']))
        def get(j):
            q=np.load(name(j));assert np.allclose(q['th'],thg[j]) and abs(q['rb']/rk[j+1]-1)<1e-12;m2=4*(sd+1)*(2*K1F(rk[j])+1)*2+4*(2*K1F(rk[j])+1)+CE.nf;ad=m2-q['c'].shape[1];assert ad>=0;c=[DD(a,b) for a,b in zip(q['c'],q['cl'])]          # (the cells may have been stored with fewer slots)
            return [v.pad(((0,ad),)*2) for v in c] if ad else c
        S,g,H=run3(CE,rk,thg,S0,get);np.savez(os.environ['SAVE'],S=S.h,Sl=S.l,th=g,H=H,neg=CE.used,count=CE.count,r=RB,nB=CE.nf,nslot=CE.nslot,beta=CE.fun.beta if CE.fun is not None else np.zeros(0));log('stored: %d negative directions counted, %d in slots'%(CE.count,CE.used))

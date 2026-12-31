"""923: the jumps of the 35 functionals  L_i = nu chi omega(m_i)  (Sections 2.4, 11, 13): guaranteed upper bounds of the largest L^2 norm over |c| <= 1 of  sum beta_i^(1/2) c_i L_i , from one side,
   (a) on the axis y = 0 (theta = 0 and pi ; the even harmonics do not vanish exactly there) , of its derivative with respect to r , and with the weight eps^(1/2) ;   (b) on the circle r = 719.87 where the harmonics 3 to 5 of the m_i end.
 On the axis  - r^2 omega_k = S_xx(rho,0)/C^2  resp.  (S_xx - m S_x)(rho,1)/Theta_x^2  with the spline S of the harmonic.  The radial cells are cut into parts of length h <= 0.02 (in rho).  There m differs from a polynomial of degree 4 by at most 32 M (h/2)^5 , and m' by 160 M (h/2)^4 , M = sup |m| for |rho - middle| < 1/2 (Cauchy) , M <= 2 m.
 So the squares of  S_xx - m S_x  and of its derivative are integrated exactly by 16 Gauss nodes up to these errors.  The other factors are replaced by their largest values (geo923.py).  chi is a polynomial of degree 5 in ln r between r = 3000 and 10147.  Rounding: extended precision ; the sums of the absolute values times 1e-17 are added.       usage: axisL.py mA.npz mF.npz"""
import sys,os;import numpy as np;from numpy import longdouble as LD
from geo923 import factors,geom
from flint import arb,ctx
ctx.prec=64;PD=11;nu=.04;Z=[np.load(f) for f in sys.argv[1:3]];beta=np.load(os.path.dirname(os.path.abspath(__file__))+'/../a909/beta916.npz')['beta'][:35]/(1-.003);sb=np.sqrt(beta);r1,r2=[float(v) for v in Z[0]['chi']];print('chi: 1 for r < %.6g , 0 for r > %.6g'%(r1,r2))
gx,gw=np.polynomial.legendre.leggauss(16);gx=gx.astype(LD);LB=np.log(r2/r1)
def cut(r):
    """upper bounds of chi and |r chi'| on an interval that starts at r (chi decreases ; |r chi'| <= 1.875/ln(r2/r1))"""
    t=np.clip(np.log(r/r1)/LB,0,1);return (1-t**3*(10-15*t+6*t*t))*(1+1e-12),(1.875/LB if r2>r>r1*.8 else 0.)
def basis(t,p,j,u):
    o=[np.ones(u.shape,LD)]
    for d in range(1,p+1):
        s=0
        for r_ in range(d): a,b=t[j+r_+1],t[j+r_+1-d];x=o[r_]/(a-b);o[r_]=s+(a-u)*x;s=(u-b)*x
        o.append(s)
    return np.stack(o,1)
def mexact(u):
    """m = Theta_xx/Theta_x at x = 1 and d m/d rho, extended precision"""
    r=np.exp(u);d=LD('0.02');pi=LD('3.14159265358979323846264338327950288');C=1/np.sqrt(1/LD('2.2')**2+r*r/(4*(r+100)));C1=-C**3*r*r*(r+200)/(8*(r+100)**2);K=(pi/C-(1-d))/d;g=np.log(np.maximum(2*K,3));g=g+np.log(g)
    for _ in range(60): g=g-(np.sinh(g)/g-K)/(np.cosh(g)/g-np.sinh(g)/g**2)
    g1=-pi*C1/(d*C*C)/(np.cosh(g)/g-np.sinh(g)/g**2);S,H=np.sinh(g),np.cosh(g);q=(1-d)+d*H;m=d*g*S/q;return m,(d*g1*S+d*g*g1*H)/q-m*d*g1*S/q
def eps(r): g=np.exp(-(r-1)**2/2.25);s=max(1-r/120.2215,0);return .06*g+(1-g)*(4.25-4*s*s)
G={k:np.zeros((35,35)) for k in ('T','D1','D2','D3','E')};R={k:np.zeros((35,35)) for k in G};err=0.
for z in Z:
    c=z['c'][:35];ks=np.log(z['rk']);nx=int(z['nxi']);t=np.r_[[ks[0]]*PD,ks,[ks[-1]]*PD].astype(LD);kk=[int(v) for v in z['ks']];cols=[(k,a) for k in kk for a in ((0,) if k==0 else (0,1))];w2=PD*(PD-1)*LD(nx)**2
    for ci,(k,a) in enumerate(cols):
        if k%2: continue
        C=c[...,ci].astype(LD);sx0=w2*(C[:,:,1]/2-3*C[:,:,0]/2);sx1=w2*(C[:,:,-2]/2-3*C[:,:,-1]/2);s1=-PD*nx*C[:,:,-1];ab=w2*(abs(C[:,:,1])+abs(C[:,:,0])+abs(C[:,:,-1])+abs(C[:,:,-2]))
        for e in range(len(ks)-1):
            if np.exp(ks[e])>=r2: break
            SR=int(np.ceil((ks[e+1]-ks[e])/.02))
            for l in range(SR):
                h=(ks[e+1]-ks[e])/SR;u0=ks[e]+l*h;r=float(np.exp(u0));re=r*np.exp(h);k_,Tx,m0,dm,H,h1,h2,m_=factors(r*(1-1e-14),h*(1+1e-10),np.array([1-1e-9,1.]))[:,0];C_,g=geom(arb(r));C0=float(C_.lower());ch,dch=cut(r);u=LD(u0)+LD(h)*(1+gx)/2;W=gw*h/2;f=nu*ch/r**2
                B=basis(t,PD,e+PD,u);tl=t[1:-1];b=basis(tl,PD-1,e+PD-1,u);dw=(t[PD+1:-1]-t[1:-PD-1])[e:e+PD]
                val=lambda s:s[:,e:e+PD+1]@B.T;der=lambda s:(PD*np.diff(s[:,e:e+PD+1],axis=1)/dw[None])@b.T;mul=lambda y,w:(y*sb[:,None]).astype(float)*np.sqrt(W*w)[None]            # integral over r: dr = r d rho
                G2=re*(re+200)*re/(4*(re+100)**2)*1.0001                                                                    # d/d rho of C^-2 (increasing)
                for nm,y,fac in (('T',val(sx0),f/C0**2),('E',val(sx0),f/C0**2*eps(re)**.5),('D1',der(sx0),f/C0**2/r)): Y=mul(y,fac**2*re);G[nm]+=Y@Y.T
                Y=mul(val(sx0),((nu*dch/r**2+2*f)/C0**2+f*G2)**2/r**2*re);R['D1']+=Y@Y.T
                m,mp=mexact(u);p,q=val(sx1),val(s1);pd,qd=der(sx1),der(s1);y0,y1=p-m*q,pd-m*qd-mp*q;d0,d1=32*2*m_*(h/2)**5,160*2*m_*(h/2)**4;
                for nm,fac in (('T',f*k_**2),('E',f*k_**2*eps(re)**.5)): Y=mul(y0,fac**2*re);G[nm]+=Y@Y.T;Y=mul(q,(2*fac*d0)**2*re);R[nm]+=Y@Y.T
                Y=mul(y1,(f*k_**2/r)**2*re);G['D2']+=Y@Y.T;Y=mul(q,(2*f*k_**2*d1/r)**2*re);R['D2']+=Y@Y.T;Y=mul(qd,(2*f*k_**2*d0/r)**2*re);R['D2']+=Y@Y.T
                Y=mul(y0,((nu*dch/r**2+(2+2*(h1+H*m_+1))*f)*k_**2/r)**2*re);R['D3']+=Y@Y.T                                    # derivative of nu chi/(r^2 Theta_x^2)
                err+=1e-34*float(((val(ab)*sb[:,None])**2*(W*re*f*f)[None]).sum())*4
top=lambda A:float(np.linalg.eigvalsh(A)[-1].clip(0))**.5*(1+1e-9)
T,E=[top(G[k])+top(R[k])+err**.5 for k in ('T','E')];D=((top(G['D1'])+top(R['D1']))**2+(top(G['D2'])+top(R['D2'])+top(R['D3']))**2)**.5+err**.5
print('axis: |L|_2 <= %.4g (errors of m: %.1e , rounding %.1e) ; with eps^(1/2) %.4g ; derivative %.4g (parts %.2g %.2g ; %.2g %.2g %.2g)'%(T,top(R['T']),err**.5,E,D,top(G['D1']),top(R['D1']),top(G['D2']),top(R['D2']),top(R['D3'])))
dl=.2;print('j = L (1 - |y|/%.1f): |j| <= %.3g , |eps^(1/2) d_y j| <= %.3g , |d_x j| <= %.3g'%(dl,(2*dl/3)**.5*T,(2/dl)**.5*E*1.001,(2*dl/3)**.5*D))
# circle r = R_F: F = - (S_rr + S_tt) = r^2 omega at 16 x 16 Gauss nodes of the cells of the last ring, then the values at the edge and the first derivatives by differentiation of the interpolants.  F is a polynomial of degree 11 times analytic factors:
# in the thin last ring and on the 104 angular intervals F differs by less than 1e-9 from a polynomial of degree 15, so the sums over the angular nodes are the integrals up to that error.
from geo923 import point,dmat
z=Z[1];ks=np.log(z['rk']).astype(LD);RF=float(z['rk'][-1]);nx=int(z['nxi']);NX=2*nx;tr=np.r_[[ks[0]]*PD,ks,[ks[-1]]*PD];tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD].astype(LD)/nx;e=len(ks)-2;hr=ks[-1]-ks[-2];u=ks[-2]+hr*(1+gx)/2;DM=dmat(gx);lag=np.array([np.prod((1-np.delete(gx,a))/(gx[a]-np.delete(gx,a))) for a in range(16)],LD)
def bder(t,p,j,u):
    """values and first two derivatives of the B-splines j..j+p-th on the knot interval: (3, len(u), p+1)"""
    o=[basis(t,p,j+p,u)]
    for d in (1,2):
        q=p-d;tl=t[d:len(t)-d];b=basis(tl,q,j+q,u)
        for l in range(d,0,-1):
            tk=t[l-1:len(t)-l+1];pp=p-l+1;w=(tk[pp+1:len(tk)-1]-tk[1:len(tk)-pp-1])[j:j+pp];x=b*pp/w[None];b=np.concatenate([-x,0*x[:,:1]],1)+np.concatenate([0*x[:,:1],x],1)
        o.append(b)
    return np.stack(o)
BR=bder(tr,PD,e,u);BX=[bder(tx,PD,l//2,(l+(1+gx)/2)/NX) for l in range(NX)];AA={k:np.zeros((35,35)) for k in ('L','Lr','Lt')}
for ci,k in enumerate((3,3,4,4,5,5)):
    v=z['c'][:35,e:e+PD+1,:,ci].astype(LD);full=np.concatenate([0*v[:,:,:1],v,0*v[:,:,:1]],2) if k%2==0 else np.concatenate([v[:,:,:1],v,v[:,:,-1:]],2)
    Fs=[]
    for l in range(NX):
        cc=full[:,:,l//2:l//2+PD+1];p=lambda a,b:np.einsum('qa,iab,sb->iqs',BR[a],cc,BX[l][b]);x=(l+(1+gx)/2)/NX;k_,Tx,m,H,h1m,h2=point(u[:,None],x[None]);F=-(p(2,0)-2*H*p(1,1)+H*H*p(0,2)-h2*p(0,1)+k_**2*(p(0,2)-m*p(0,1)));Fr=np.einsum('qa,ias->iqs',DM,F)*2/hr-H*np.einsum('iqb,sb->iqs',F,DM)*2*NX;Ft=k_*np.einsum('iqb,sb->iqs',F,DM)*2*NX;at=lambda f:np.einsum('q,iqs->is',lag,f)
        kk,Te,*_=point(ks[-1:][:,None],x[None]);w=np.sqrt((gw/(2*NX)*2*Te[0].astype(float)*RF))
        for nm,y in (('L',at(F)*nu/RF**2),('Lr',(at(Fr)-2*at(F))*nu/RF**3),('Lt',at(Ft)*nu/RF**3)): y=(y*sb[:,None]).astype(float)*w[None];AA[nm]+=y@y.T
n_={k:top(v) for k,v in AA.items()};tr_={k:float(np.trace(v))**.5 for k,v in AA.items()};c0=(.002*.012)**-.25
print('circle r = %.6g: |L|_2 <= %.3g , |d_r L|_2 <= %.3g , |d_t L|_2 <= %.3g ; what it adds to R: at most %.2g'%(RF,n_['L']*1.001,n_['Lr']*1.001,n_['Lt']*1.001,1.001*(tr_['L']*c0+tr_['Lr']*(RF*c0+(2*np.pi*RF)**.5*(np.log(2600.)/2/np.pi)**.5*.002**-.5))))

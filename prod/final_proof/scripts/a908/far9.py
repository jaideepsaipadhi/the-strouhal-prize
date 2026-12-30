"""914: residual of the explicit steady wake in the whole region r > R (harmonic 0).
   Parabolic coordinates x+iy = (s+it)^2 , Psi = 2st + P + L ,  L = sum s^-n ln^j(s) l_nj(t).  With W = omega = -(L_ss + L_tt)/(4(s^2+t^2)):
      E = (2s + Psi'_t) W_s - (2t + Psi'_s) W_t - nu (W_ss + W_tt) ,   F_ext(zeta) = 2 int int_{t>0} E zeta ds dt.
   l_00 = -p0 erfc(t/sqrt nu) exactly ; the other l_nj are polynomials on [0,Z sqrt nu], zero beyond, with four vanishing derivatives at the end.   E is a finite sum of s^-a ln^j(s) e_aj(t): the order a = 2 vanishes identically.
   int E zeta dt = m(s) zeta_t(s,0) + int Rh zeta_tt dt ,  m = int t E dt , Rh = int_t^inf (t'-t) E dt'.     usage: far9.py WAKE R"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
import numpy as np;from numpy import longdouble as LD
from math import comb
from wakeorb import wake
import wake9
from wake9 import Z,NC
from flint import arb,ctx
ctx.prec=100;nu=LD(4)/100;sq=np.sqrt(nu);NG=300;TM=10                                          # grid of NG+1 points, terms (t/s)^m up to TM
pi=LD(3.14159265358979323846)+LD(float((arb.pi()-arb(3.14159265358979323846)).mid()))
xg=np.cos(pi*np.arange(NG+1)/NG)[::-1].astype(LD);zg=Z*(xg+1)/2;tg=sq*zg
def cder(a):
    """derivative of a Chebyshev series on [-1,1]"""
    n=len(a);b=np.zeros(n+1,LD)
    for k in range(n-1,0,-1): b[k-1]=(b[k+1] if k+1<n+1 else 0)+2*k*a[k]
    b[0]/=2;return b[:n]
def cval(a,x):
    b1=b2=0*x
    for q in range(len(a)-1,0,-1): b1,b2=2*x*b1-b2+a[q],b1
    return x*b1-b2+a[0]
FT=np.cos(pi*np.outer(np.arange(NG+1),np.arange(NG+1)[::-1])/NG).astype(LD);wt=np.ones(NG+1,LD);wt[0]=wt[-1]=LD(1)/2
def coef(v): c=2/LD(NG)*(FT*wt)@(v*wt) if False else 2/LD(NG)*(FT@(v*wt));c[0]/=2;c[-1]/=2;return c
def cmul(a,b):
    """product of two Chebyshev series (coefficients)"""
    a,b=np.trim_zeros(a,'b'),np.trim_zeros(b,'b');o=np.zeros(NG+1,LD)
    for i,v in enumerate(a):
        for j,w in enumerate(b): o[i+j]+=v*w/2;o[abs(i-j)]+=v*w/2
    return o
def cut(c,n): c=c.copy();c[n+1:]=0;return c
class Ser:
    """sum over (a,j) of s^-a ln^j(s) times functions of t (values on the grid)"""
    def __init__(s,d=None): s.d=d or {}
    def __add__(s,o): d=dict(s.d);[d.__setitem__(k,d[k]+v if k in d else v) for k,v in o.d.items()];return Ser(d)
    def __mul__(s,o):
        if not isinstance(o,Ser): return Ser({k:v*o for k,v in s.d.items()})
        d={}
        for (a,i),v in s.d.items():
            for (b,j),w in o.d.items(): k=(a+b,i+j);d[k]=d.get(k,0)+v*w
        return Ser(d)
    def __neg__(s): return s*LD(-1)
    def __sub__(s,o): return s+(-o)
    def ds(s):
        d={}
        for (a,j),v in s.d.items():
            d[a+1,j]=d.get((a+1,j),0)-a*v
            if j: d[a+1,j-1]=d.get((a+1,j-1),0)+j*v
        return Ser(d)
def lcoefs(W,p0):
    """Chebyshev coefficients of the functions l_nj, (n,j) != (0,0), as they are used in the definition of the flow: the computed ones, times 1 - q1 (q1 = 1 with three vanishing derivatives at the end t = Z sqrt nu, below 1e-12 for z < 5 and below 1e-4 for z < 6), plus a tiny correction such that L + P = 0 holds exactly on the axis t = 0"""
    ax={}
    for kind,n,j,co in W.H:
        co=-2*p0/pi if (n,j)==(0,1) else LD(float(co));c,d=LD(1),LD(0)
        for q in range(j+1):                                                   # (-i pi/2)^q = c + i d , term ln^(j-q) s
            ax[n,j-q]=ax.get((n,j-q),LD(0))-co*comb(j,q)*(c if kind=='re' else d);c,d=d*pi/2,-c*pi/2
    out={};u=xg-1;v=xg+1;K_=64;tay=[LD(1),-LD(K_)/2,LD(K_*(K_+1))/8,-LD(K_*(K_+1)*(K_+2))/48];q0=((1-xg)/2)**24*(1+12*v+78*v**2+364*v**3);q1=((1+xg)/2)**K_*sum(tay[q]*u**q for q in range(4))
    C_=cut(coef(1-q1),K_+3);Q0=cut(coef(q0),27)
    for k,l in W.l.items():
        if k==(0,0) or abs(l).max()<1e-300: continue
        a=np.r_[wake9.chder(l[:,None],0)[:,0].astype(LD),np.zeros(NG-NC,LD)];w=cval(a,xg);a=cmul(a,C_);dl=ax.get(k,LD(0))-(a*(-1)**np.arange(NG+1)).sum();out[k]=(a+dl*Q0,float(abs(l).max()),float(abs(w[zg>6.5]).max()),float(dl))
    return out
def build(z,verbose=True,W=None,p0=None):
    if W is None: W=wake(z);p0=LD(float(z['q'][0]))
    p0=LD(p0);L=[{} for _ in range(5)];big={}
    for k,(a,s1,s2,s3) in lcoefs(W,p0).items():
        big[k]=(s1,max(s2,abs(s3)))
        c=a
        for q in range(5): L[q][k]=cval(c,xg)*(2/LD(Z)/sq)**q;c=cder(c)
    g=np.exp(-zg*zg);sp=np.sqrt(pi);erfc=np.array([LD(float(arb(float(q)).erfc().mid())) for q in zg]);l0=[-p0*erfc,p0*2/sp*g/sq,-p0*4/sp*zg*g/nu,p0/sp*(8*zg**2-4)*g/sq**3,-p0/sp*(16*zg**3-24*zg)*g/nu**2]
    Lf=[Ser({**{k:v for k,v in L[q].items()},(0,0):l0[q]}) for q in range(5)]
    # harmonic part: derivatives with respect to s and t
    Ps,Pt=Ser(),Ser()
    for kind,n,j,co in W.H:
        co=-2*p0/pi if (n,j)==(0,1) else LD(float(co))
        for c1,m,jj in ((-n,n+1,j),(j,n+1,j-1)):
            if c1==0 or jj<0: continue
            for k in range(jj+1):                                            # C(jj,k) ln^k s * (1+i tau)^-m (ln(1+i tau) - i pi/2)^(jj-k)
                for q in range(TM+1):
                    f=wake9._ser(m,jj-k,q)*(1j)**q;f=LD(comb(jj,k))*c1*co*np.clongdouble(f);re=f if True else 0;tq=tg**q
                    vs,vt=(f.real,(1j*f).real) if kind=='re' else (f.imag,(1j*f).imag);key=(m+q,k);Ps.d[key]=Ps.d.get(key,0)+vs*tq;Pt.d[key]=Pt.d.get(key,0)+vt*tq
    return W,p0,Lf,Ps,Pt,big
def residual(z,verbose=True):
    W,p0,Lf,Ps,Pt,big=build(z);D=lambda f,n:f if n==0 else D(f.ds(),n-1)
    # h = 1/(4(s^2+t^2)) and its t derivatives as series in t^2/s^2
    H0=Ser({(2+2*i,0):LD((-1)**i)/4*tg**(2*i) for i in range(TM//2+1)});H1=Ser({(2+2*i,0):LD((-1)**i)/4*(2*i)*tg**(2*i-1) for i in range(1,TM//2+1)});H2=Ser({(2+2*i,0):LD((-1)**i)/4*(2*i)*(2*i-1)*tg**(2*i-2) for i in range(1,TM//2+1)})
    Q=[D(Lf[q],2)+Lf[q+2] for q in range(3)];om=-(H0*Q[0]);omt=-(H0*Q[1]+H1*Q[0]);omtt=-(H0*Q[2]+H1*Q[1]*LD(2)+H2*Q[0]);oms=om.ds();omss=oms.ds();one=np.ones(NG+1,LD);A=Ser({(-1,0):2*one})+Pt+Lf[1];B=Ser({(0,0):2*tg})+Ps+Lf[0].ds();E=A*oms-B*omt-(omss+omtt)*nu;return W,E,om,A,B,big
if __name__=='__main__':
    z=dict(np.load(sys.argv[1]));R=float(sys.argv[2]);N=int(z['N']);W,E,om,A,B,big=residual(z);sR=np.sqrt(R);lnR=np.log(sR)
    print('p0 %.10g, N=%d ; largest order-2 coefficient (exactly zero in theory): %.1e ; sizes of l_nj and of their values at the end: '%(float(z['q'][0]),N,max([float(abs(v).max()) for (a,j),v in E.d.items() if a==2]+[0]))+' '.join('%d,%d:%.1e/%.0e'%(*k,*v) for k,v in sorted(big.items())))
    # integrals over t: Clenshaw-Curtis weights, running integrals by coefficients
    def anti(v):
        """int_t^end v dt on the grid"""
        c=coef(v);b=np.zeros(NG+2,LD);cc=np.r_[c,0,0];b[1]=cc[0]-cc[2]/2
        for k in range(2,NG+1): b[k]=(cc[k-1]-cc[k+1])/(2*k)
        w=cval(b[:NG+1],xg);return (w[-1]-w)*Z*sq/2
    T={}
    for (a,j),v in sorted(E.d.items()):
        if a==2: continue
        Q_=anti(v);Rh=anti(Q_);T[a,j]=(float(Rh[0]+nu*(om.d[a,j][0] if (a,j) in om.d else 0)),float(anti(Rh**2)[0])**.5,float(anti((Rh*tg)**2)[0])**.5,float(abs(v).max()))
    from scipy.integrate import quad
    I=lambda p,q:quad(lambda y:np.exp(-p*y)*(y+lnR)**q,0,np.inf)[0]*sR**(-p)                              # int_{sR}^inf s^(-p-1) ln^q s ds
    # axis term: 2 int m(s) 2 s z_x ds = 2 int m z_x dx <= 2 (int m^2 x (1+ln x)^2 dx)^(1/2) 1.52 |grad z| ,  x = s^2 ;  triangle inequality over the terms
    ax=sum(2*1.523*abs(m)*(10*I(2*a-4,2*j+2))**.5 for (a,j),(m,_,_,_) in T.items())                                      # x = s^2 , dx = 2 s ds , (1 + 2 ln s)^2 <= 5 ln^2 s for s > 70 ; m contains the jump of the vorticity on the axis
    tr=sum(2*2**-.5*(4*(1+1e-3)*I(2*a-3,2*j)*q**2)**.5 for (a,j),(_,q,_,_) in T.items());ho=sum(2*2**-.5*2*2*((1+1e-3)*I(2*a-3,2*j+2)*1.25*q**2)**.5 for (a,j),(_,q,_,_) in T.items())
    c=1/(.3*.04)**.5;print('r > %g: bound of |F_ext| : axis force %.2e , transverse part %.2e , lower order %.2e'%(R,ax*c,tr*c,ho*c))
    print('largest terms (a,j: axis moment, norm of Rh, max of e at s_R): '+' ; '.join('%d,%d: %.1e %.1e %.1e'%(a,j,T[a,j][0]*sR**-a*lnR**j,T[a,j][1]*sR**-a*lnR**j,T[a,j][3]*sR**-a*lnR**j) for a,j in sorted(T,key=lambda k:-T[k][1]*sR**-k[0]*lnR**k[1])[:12]))
    # harmonics 1..3 beyond R: f_k = u_k om_0 with u_k = potential tail, |u_k| <= sum_n n |c_n| (rm/r)^n / r ;  int_{half} |f_k|^2 dA , dA = 4 r ds dt <= 4 s^2 (1+t^2/s^2) ds dt
    if 'tk' in z:
        for k in sorted(set(int(a) for a in z['tk'])):
            tl=[(int(n),abs(complex(c)),float(rm)) for a,n,c,rm in zip(z['tk'],z['tn'],z['tc'],z['trm']) if int(a)==k];u=sum(n*c*(rm/R)**n for n,c,rm in tl)                                       # |u_k| <= u/r for r > R, and u decreases at least like 1/r
            o2=sum(float(abs(v).max())*sR**(2-a)*lnR**j for (a,j),v in om.d.items());                                                         # |om_0| <= o2/s^2 (all terms decrease faster)
            q=sum(np.sqrt(float(anti(v*v)[0]))*sR**(2-a)*lnR**j for (a,j),v in om.d.items())                                             # (int om_0^2 dt)^(1/2) <= q/s^2
            # |u_k| <= u R/r^2 , r >= s^2 , dA = 4 r ds dt :  int |f_k|^2 <= 4 u^2 R^2 q^2 int_{sR} s^-10 ds (1+1e-3) = (4/9)(1+1e-3) u^2 q^2 sR^-5
            print('harmonic %d beyond r = %g: |u| <= %.2e/r , |om_0| <= %.2f/r , contribution to the dual norm <= %.2e'%(k,R,u,o2,2/.002**.5*np.sqrt(4/9*u*u*q*q*(1+1e-3)*sR**-5)))

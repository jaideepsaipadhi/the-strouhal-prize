"""923: the residual of the explicit steady wake for ALL radii r > R at once, in ball arithmetic (Arb).   Replaces far9.py (914 section 5), which has no bounds for the rounding errors.

 Parabolic coordinates x + i y = (s + i t)^2 , r = s^2 + t^2 ,  Psi = 2 s t + P + L as in wakearb.py.  With Lam = L_ss + L_tt the vorticity is  W = - Lam/(4 r) , and the residual of the vorticity equation, multiplied by 4 r, is
     E = A W_s - B W_t - nu (W_ss + W_tt) ,  A = 2 s + P_t + L_t ,  B = 2 t + P_s + L_s ;
     4 r^2 E = A (2 s Lam - r Lam_s) - B (2 t Lam - r Lam_t) + nu ( r (Lam_ss + Lam_tt) - 4 (s Lam_s + t Lam_t) + 4 Lam ) =: N .
 Expansion in t/s:  1/(4 r^2) = s^-4/4 sum_i (-1)^i (i+1) (t/s)^(2i) , up to 7 (t/s)^12 after i = 5 ;  the derivatives of P are power series in t/s with Cauchy bounds for the rest after (t/s)^10.
 So  E = sum_{a,j} s^-a ln^j(s) e_aj(t) + rest.   For half of the pairing  F+ = int m zeta_t(s,0) ds + int int Q zeta_tt ds dt ,  m = int t E dt + nu W(s,0) ,  Q(t) = int_t^T0 (t'-t) E dt'.
 The moment m of the order a = 2 vanishes for every function l_00 , see the paper.   The functions of t are polynomials in z = t/sqrt nu ; erfc is replaced by its Taylor polynomial at 0 , the rest is an alternating series.
 usage: farres.py WAKE.npz R [T]        (T: the linearisation at the wake in the direction of the field T_0 , for the solutions x_i)"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from math import comb
from flint import arb,arb_poly,acb,acb_series,ctx
import wakearb;from wakearb import Wake,mag
ctx.prec=1200;nu=arb(4)/100;sq=nu.sqrt();T0=8*sq;Z=arb(8);TM=10;KE=330
data=dict(np.load(sys.argv[1]));R=arb(float(sys.argv[2]));TAN=len(sys.argv)>3
s0=(R-T0**2).sqrt();ls0=s0.log();tau=T0/s0
class S:
    """sum of s^-a ln^j(s) times polynomials in z"""
    def __init__(s,d=None): s.d=d or {}
    def __add__(s,o): d=dict(s.d);[d.__setitem__(k,d[k]+v if k in d else v) for k,v in o.d.items()];return S(d)
    def __mul__(s,o):
        d={}
        if not isinstance(o,S): return S({k:v*o for k,v in s.d.items()})
        for (a,i),v in s.d.items():
            for (b,j),w in o.d.items(): k=(a+b,i+j);x=v*w;d[k]=d[k]+x if k in d else x
        return S(d)
    def __neg__(s): return s*arb(-1)
    def __sub__(s,o): return s+(-o)
    def ds(s):
        d={}
        for (a,j),v in s.d.items():
            if a: k=(a+1,j);x=v*arb(-a);d[k]=d[k]+x if k in d else x
            if j: k=(a+1,j-1);x=v*arb(j);d[k]=d[k]+x if k in d else x
        return S(d)
    def dt(s): return S({k:v.derivative()*(1/sq) for k,v in s.d.items()})
    def sh(s,n): return S({(a-n,j):v for (a,j),v in s.d.items()})                          # times s^n
z_=arb_poly([0,1]);t_=z_*sq
def erfc_poly():
    """Taylor polynomial with KE terms: erfc z = 1 - 2/sqrt(pi) sum (-1)^k z^(2k+1)/(k! (2k+1)) ; for z <= 8 and up to four derivatives the rest is an alternating series with decreasing terms"""
    c=[arb(0)]*(2*KE+2);c[0]=arb(1);f=arb(1);g=2/arb.pi().sqrt()
    for k in range(KE+1):
        if k: f=f*k
        c[2*k+1]=-g*(-1)**k/(f*(2*k+1))
    k=KE+1;rest=g*Z**(2*k+1)/(f*k)*(2*k)**4;return arb_poly(c),mag(rest)
EC,erest=erfc_poly()
def fields(name):
    """L, P_s, P_t (truncated series) and bounds of the rests of P_s, P_t:  |rest| <= sum G s^-(m+TM+1) ln^k(s)  as a list"""
    w=Wake(data,name,M=2);X=z_*(arb(1)/4)-1;L=S({(0,0):EC*(-w.p0)});[L.d.__setitem__(k,p(X)) for k,p in w.P.items()];Ps,Pt,rest={},{},{}
    for kind,n,j,co in w.H:
        for c1,jj in ((-n,j),(j,j-1)):
            if c1==0 or jj<0: continue
            m=n+1
            for k in range(jj+1):                                                         # C(jj,k) ln^k s (1+i q)^-m (ln(1+i q) - i pi/2)^(jj-k) , q = t/s
                f=(1+acb_series([0,1],prec=TM+1))**(-m)*((1+acb_series([0,1],prec=TM+1)).log()-acb(0,arb.pi()/2))**(jj-k);fc=list(f)
                for q in range(TM+1):
                    v=(fc[q] if q<len(fc) else acb(0))*acb(0,1)**q*comb(jj,k)*c1*co;iv=v*acb(0,1);vs,vt=(v.real,iv.real) if kind==0 else (v.imag,iv.imag);tq=t_**q;key=(m+q,k)
                    Ps[key]=Ps.get(key,arb_poly([0]))+tq*vs;Pt[key]=Pt.get(key,arb_poly([0]))+tq*vt
                key=(m+TM+1,k);rest[key]=rest.get(key,arb(0))+abs(co)*comb(jj,k)*abs(c1)*arb(2)**m*(arb.pi()/2+arb(2).log())**(jj-k)*(2*T0)**(TM+1)*arb('1.02')          # Cauchy on |w| = 1/2
    return w,L,S(Ps),S(Pt),rest
def lam(L):
    d=L.ds();Lt=L.dt();return d.ds()+Lt.dt(),d,Lt
def V(La):
    """2 s Lam - r Lam_s , 2 t Lam - r Lam_t , the viscous part"""
    a,b=La.ds(),La.dt();t2=t_*t_;r=lambda f:f.sh(2)+f*t2
    return La.sh(1)*arb(2)-r(a),La*(t_*2)-r(b),(r(a.ds()+b.dt())-(a.sh(1)+b*t_)*arb(4)+La*arb(4))*nu
w,L,Ps,Pt,rP=fields('');La,Ls,Lt=lam(L);V1,V2,V3=V(La);one=arb_poly([1]);A=S({(-1,0):one*2})+Pt+Lt;B=S({(0,0):t_*2})+Ps+Ls
if not TAN: N=A*V1-B*V2+V3;W0=La;RN=[(rP,V1),(rP,V2)]
else: w1,L1,Ps1,Pt1,rP1=fields('T');Lb,Ls1,Lt1=lam(L1);U1,U2,U3=V(Lb);N=(Pt1+Lt1)*V1+A*U1-(Ps1+Ls1)*V2-B*U2+U3;W0=Lb;RN=[(rP1,V1),(rP1,V2),(rP,U1),(rP,U2)]
E=S()
for i in range(TM//2+1): E=E+(N*(t_**(2*i)*(arb((-1)**i*(i+1))/4))).sh(-4-2*i)
def supp(p):
    """bound of |p| on 0 <= z <= 8 (values on 64 pieces, Taylor coefficients in balls)"""
    o=0.;h=arb(1)/16
    for i in range(64):
        c=list(p(arb_poly([h*(2*i+1),1])));x=arb(0);q=arb(1)
        for v in c: x+=abs(v)*q;q=q*h
        o=max(o,mag(x))
    return o
def I(p,q):
    """int_{s0}^inf s^(-p-1) ln^q s ds"""
    assert p>0;o=arb(0);c=arb(1)
    for k in range(q,-1,-1): o+=c*ls0**k/arb(p)**(q-k+1);c=c*k
    return o*(-p*ls0).exp()
lo={k:supp(v) for k,v in E.d.items() if k[0]<=2};print('orders a <= 2 (they vanish): largest coefficient %.1e ; erfc: rest of the Taylor polynomial %.1e'%(max(lo.values()),erest))
assert max(lo.values())<1e-40
axis=tran=low=arb(0);tab=[]
for (a,j),e in sorted(E.d.items()):
    if a<=2: continue
    an=lambda p:(lambda q:arb_poly([q(Z)])-q)(p.integral())*sq                              # int_t^T0 p dt
    Q1=an(e);Q=an(Q1);m=Q(arb(0))+nu*((W0.d[a-2,j](arb(0)) if (a-2,j) in W0.d else arb(0))*(-arb(1)/4));q2=(Q*Q).integral()(Z)*sq;q=(q2+arb(0,1e-60)).upper().sqrt() if mag(q2)>0 else arb(0);m=arb(mag(m))
    x,y,v=2*arb('1.53')*m*(10*I(2*a-4,2*j+2)).sqrt(),2*arb('.5').sqrt()*(4*arb('1.001')*I(2*a-3,2*j)).sqrt()*q,8*arb('.5').sqrt()*(arb('1.001')*I(2*a-3,2*j+2)*arb('1.25')).sqrt()*q
    axis+=x;tran+=y;low+=v;tab.append((mag(x+y+v),a,j,mag(m),mag(q)))
# the rests of the two expansions:  |E - E_T| <= s^-4/4 ( 7 (t/s)^12 |N| + sum rest(P') |V| )  , all with a power s^-(>=14) ; |m| <= T0^2/2 sup , |Q| <= T0^2/2 sup , |Q|_2 <= T0^(5/2)/2 sup
c0=arb(1)/(arb('.3')*nu).sqrt();rem=arb(0)
def addrem(a,j,g):
    global rem
    assert a>=4;rem+=g*(T0**2/2*2*arb('1.53')*(10*I(2*a-4,2*j+2)).sqrt()+T0**arb('2.5')/2*(2*arb('.5').sqrt()*(4*arb('1.001')*I(2*a-3,2*j)).sqrt()+8*arb('.5').sqrt()*(arb('1.001')*I(2*a-3,2*j+2)*arb('1.25')).sqrt()))
for (a,j),v in N.d.items(): addrem(a+4+TM+2,j,arb(7)/4*T0**(TM+2)*supp(v))
for rp,V_ in RN:
    SV={k:supp(v) for k,v in V_.d.items()}
    for (a,j),g in rp.items():
        for (b,k),v in SV.items(): addrem(a+b+4,j+k,g/4*v)
f=lambda x:mag(x*c0)
print('r > %s , %s: contribution to the dual norm (without C_0): axis %.3e , transverse part %.3e , lower order %.3e , rests of the expansions %.1e ; together %.3e'%(sys.argv[2],'linearisation for T_0' if TAN else 'the wake',f(axis),f(tran),f(low),f(rem),f(axis+tran+low+rem)))
tab.sort(reverse=True);print('largest terms: '+' ; '.join('a=%d j=%d: %.1e (m %.1e, Q %.1e)'%(a,j,float(x)*float(c0),m,q) for x,a,j,m,q in tab[:8]))

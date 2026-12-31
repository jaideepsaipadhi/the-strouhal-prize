"""923: upper bounds of the explicit steady wake and of its derivatives for ALL radii r >= R at once, with every error bounded (ball arithmetic, library Arb).

 Parabolic coordinates  x + i y = (s + i t)^2 , r = s^2 + t^2 .  The stream function is  2 s t + P + L ,
   L = sum_{n,j} s^-n ln^j(s) l_nj(t)  for 0 <= t <= T0 = 8 sqrt(nu) , zero beyond ;   P = sum of Re or Im of  c zeta^-n (ln zeta - i pi/2)^j ,  zeta = s + i t .
   l_00 = -p0 erfc(t/sqrt nu) ;  the other l_nj are polynomials:  l_nj = a_nj (1 - q1) + d_nj q0 , a_nj given by its Chebyshev coefficients (data), q0 and q1 fixed polynomials, d_nj such that L + P = 0 for t = 0 .
 A derivative of L with respect to x and y is a finite sum of terms  v s^i t^k h^m d_s^p d_t^q L ,  h = 1/(4 r).  With h = (1/(4 s^2)) (1 + t^2/s^2)^-1  it is  sum_ab s^-a ln^b(s) c_ab(t)  up to a relative change of each term by at most m t^2/s^2.
 For s >= s0 :  s^a0 |sum| <= E(t) := sum_ab |c_ab(t)| sup_{s>=s0} s^(a0-a) ln^b s .
 The c_ab are computed at the points t_i = i T0/M from Taylor expansions in ball arithmetic.  Between two points |c| is at most the linear interpolant of |c| plus (T0/M)^2/8 sup |c''| , and sup |c''| comes from the same Taylor coefficients.
 The sums over the terms are made in double precision; the sum of the absolute values bounds the rounding error (at most 1e4 operations, so 2e-12 of that sum is more than enough)."""
import sys,os,time;HERE=os.path.dirname(os.path.abspath(__file__))
import numpy as np
from math import comb,factorial
from flint import arb,arb_poly,arb_series,ctx
ctx.prec=420
nu=arb(4)/100;sq=nu.sqrt();T0=8*sq;ROUND=2e-12;QM=6                                       # derivatives with respect to t up to the order QM
f_=lambda v:float(v.mid());up=lambda v:float((v.mid()+v.rad()).upper()) if hasattr(v,'upper') else float(v)
def mag(v): return float(abs(v).upper())*(1+1e-15)
def cheb_to_mono(a):
    """sum a_k T_k(X) as a polynomial in X (balls)"""
    p,q=arb_poly([1]),arb_poly([0,1]);o=arb_poly([a[0]])+q*(a[1] if len(a)>1 else 0);x2=arb_poly([0,2])
    for k in range(2,len(a)): p,q=q,x2*q-p;o+=q*a[k]
    return o
class Wake:
    def __init__(w,data,name='',M=1000):
        """data: npz with n, j, a (coefficients), p0, kind (0: Re, 1: Im), hn, hj, hc"""
        w.M=M;p0=arb(float(data[name+'p0']));w.p0=p0;pi=arb.pi();w.H=[(int(k),int(n),int(j),(-2*p0/pi if (int(n),int(j))==(0,1) else arb(float(c)))) for k,n,j,c in zip(data[name+'kind'],data[name+'hn'],data[name+'hj'],data[name+'hc'])]
        ax={}                                                                              # values of -P on the axis t = 0
        for kind,n,j,co in w.H:
            c,d=arb(1),arb(0)
            for q in range(j+1): ax[n,j-q]=ax.get((n,j-q),arb(0))-co*comb(j,q)*(c if kind==0 else d);c,d=d*pi/2,-c*pi/2
        X=arb_poly([0,1]);v=X+1;u=X-1;K=64;hf=arb(1)/2;q0=((1-X)*hf)**24*(1+12*v+78*v**2+364*v**3);q1=((1+X)*hf)**K*(1-u*(arb(K)/2)+u**2*(arb(K*(K+1))/8)-u**3*(arb(K*(K+1)*(K+2))/48))
        w.keys=[(int(n),int(j)) for n,j in zip(data[name+'n'],data[name+'j'])];assert (0,0) not in w.keys
        for k in ax: assert k in w.keys or k==(0,0) or mag(ax[k])<1e-30,('value on the axis without a function',k,ax[k])
        assert mag(ax[0,0]+p0)<1e-60                                                       # P = p0 on the axis in the order 0, and l_00(0) = -p0
        pol={}
        for k,a in zip(w.keys,data[name+'a']): p=cheb_to_mono([arb(float(c)) for c in a])*(1-q1);pol[k]=p+(ax.get(k,arb(0))-p(arb(-1)))*q0
        w.h=1/arb(M);w.dt=T0/M;w.t=np.array([f_(w.dt*i) for i in range(M+1)]);sc=2/T0       # X = 2 t/T0 - 1 , points X_i = -1 + 2 i/M , t-spacing dt ; half cells |X - X_i| <= 1/M
        ks=[(0,0)]+w.keys;w.ks=ks;w.V=np.zeros((QM+1,len(ks),M+1));w.B=np.zeros((QM+1,len(ks),M+1));dl=float((1/arb(M)).upper())
        for c,k in enumerate(ks):
            for i in range(M+1):
                if k==(0,0):                                                                # l_00 = -p0 erfc(z), z = t/sqrt nu: Taylor series at the point and a bound of the derivatives on the half cell from the ball
                    z=w.dt*i/sq;s=arb_series([z,1],prec=QM+1).erfc();rad=w.dt/2/sq;zb=arb(f_(z),0)+arb(0,mag(rad)*(1+1e-12)) if i else arb(f_(z),0)+arb(0,mag(rad)*(1+1e-12));sb=arb_series([zb,1],prec=QM+1).erfc();cs=list(s);cb=list(sb)
                    for q in range(QM+1): g=-p0*factorial(q)/sq**q;x=(cs[q] if q<len(cs) else arb(0))*g;w.V[q,c,i]=f_(x);w.B[q,c,i]=mag((cb[q] if q<len(cb) else arb(0))*g)
                    continue
                co=list(pol[k](arb_poly([arb(-1)+arb(2*i)/M,1])));ab=np.array([mag(x) for x in co]);n=len(co)
                for q in range(QM+1):
                    g=factorial(q)*sc**q;x=co[q]*g if q<n else arb(0);assert mag(x-f_(x))<=1e-13*mag(x)+1e-60;w.V[q,c,i]=f_(x);m=np.arange(q,n);w.B[q,c,i]=mag(sc**q)*float((np.array([float(factorial(int(j))//factorial(int(j)-q)) for j in m])*ab[q:]*dl**(m-q)).sum())*(1+1e-10)
        w.P=pol
    # the algebra of derivatives: {(i,k,m,p,q): v}  stands for  sum v s^i t^k h^m d_s^p d_t^q L
    def setR(w,R): w.R=arb(R);w.s0=(w.R-T0**2).sqrt();w.tau=float((T0**2/w.s0**2).upper());w.q=1+w.tau;w.ls=float(w.s0.log().mid());return w
    def terms(w,a,mon=(0,0)):
        """list of (key, coefficient, extra error factor, i, k, m, p, q)"""
        o=[]
        for (i,k,m,p,q),v in a.items():
            for c,(n,j) in enumerate(w.ks):
                P={j:1}
                e=n
                for _ in range(p):
                    Q={}
                    for b,g in P.items():
                        Q[b]=Q.get(b,0)-e*g
                        if b: Q[b-1]=Q.get(b-1,0)+b*g
                    P=Q;e+=1
                for b,g in P.items():
                    if g: o.append(((e-i+2*m,b),float(v)*g/4.**m,m,k,q,c))
        return o
    def coef(w,a):
        """for the powers (a,b): values at the points, sums of the absolute values, bounds of the second derivative and of m |term| on the half cells"""
        t=w.t;dt=float((w.dt/2).upper());tu=t+dt;D={}
        for key,g,m,k,q,c in w.terms(a):
            d=D.setdefault(key,[np.zeros(w.M+1) for _ in range(4)]);tk=t**k;x=g*tk*w.V[q,c];d[0]+=x;d[1]+=abs(x)
            G=abs(g);s2=tu**k*w.B[q+2,c]+(2*k*tu**(k-1)*w.B[q+1,c] if k else 0)+(k*(k-1)*tu**(k-2)*w.B[q,c] if k>1 else 0);d[2]+=G*s2;d[3]+=G*m*tu**k*w.B[q,c]
        return D
    def weight(w,e,b):
        """sup_{s >= s0} s^-e ln^b s"""
        if e==0: assert b==0;return 1.
        assert e>0;s0=w.s0;ls=s0.log()
        if b and arb(b)/e>ls: return mag((arb(b)/e)**b*(-arb(b)).exp())
        return mag(ls**b*(-e*ls).exp())
    def env(w,a,a0):
        """E at the points , and the addition S between the points: |a| s^a0 <= linear interpolant of E + max of S at the two ends"""
        E=np.zeros(w.M+1);S=np.zeros(w.M+1);h2=float((w.dt**2/8).upper())
        for (p,b),(v,ab,s2,s3) in w.coef(a).items():
            e=p-a0
            if e<0 or (e==0 and b>0): assert ab.max()==0 or abs(v).max()<=ROUND*ab.max(),('leading power',p,b,abs(v).max(),ab.max());assert ab.max()==0,('this power must cancel exactly',p,b,ab.max());continue
            g=w.weight(e,b);E+=g*(abs(v)+ROUND*ab);S+=g*(h2*s2+w.tau*s3)
        S=np.maximum(S[:-1],S[1:])*(1+1e-9);return E*(1+1e-9),S
    def sup(w,a,a0,wt=None):
        """sup of s^a0 |a| ; wt: values of an increasing weight at the points"""
        E,S=w.env(a,a0);m=np.maximum(E[:-1],E[1:])+S
        if wt is not None: m=m*wt[1:]
        return float(m.max())*(1+1e-12)
    def int(w,a,a0,p,wt=None):
        """int_0^T0 (s^a0 |a|)^p dt , p = 1 or 2 ; wt: increasing weight inside the integral (values at the points), or 't' for the weight t"""
        E,S=w.env(a,a0);u,v=E[:-1]+S,E[1:]+S;c=(u+v)/2 if p==1 else (u*u+u*v+v*v)/3
        if isinstance(wt,str): t0,h=w.t[:-1],np.diff(w.t);c=(t0*(u+v)/2+h*(u/6+v/3) if p==1 else t0*(u*u+u*v+v*v)/3+h*(u*u/12+u*v/6+v*v/4))*(1+1e-12)          # the weight t itself, integrated exactly
        elif wt is not None: c=c*wt[1:]
        return float(c.sum()*float(w.dt.upper()))*(1+1e-11)
    def pot(w,d,r=None):
        """bound of r^d |D^d P| for every derivative of order d with respect to x, y (d = 0: of P without the terms that do not decrease) , for all radii >= r"""
        r=w.R if r is None else arb(r);out=arb(0);l=((r.log()/2)**2+(arb.pi()/2)**2).sqrt()
        for kind,n,j,co in w.H:
            T={(n,j):arb(1)}
            for _ in range(d):
                Q={}
                for (n_,j_),v in T.items():                                                # d/dz = (1/(2 zeta)) d/dzeta , all terms with a plus
                    Q[n_+2,j_]=Q.get((n_+2,j_),arb(0))+arb(n_)/2*v
                    if j_: Q[n_+2,j_-1]=Q.get((n_+2,j_-1),arb(0))+arb(j_)/2*v
                T=Q
            for (n_,j_),v in T.items():
                if v==0: continue
                e=arb(n_)/2-d;assert (e==0 and j_==0) or (e>0 and j_<e*r.log()),('not decreasing',n_,j_,d)         # d/dr ln(l^j r^-e) <= (j/ln r - e)/r
                out+=abs(co)*v*(-e*r.log()).exp()*l**j_
        return mag(out)
L={(0,0,0,0,0):1}
def _add(o,k,v):
    if v: o[k]=o.get(k,0)+v
def dx(a):
    """d/dx: s_x = 2 h s , t_x = -2 h t , h_x = -16 h^3 (s^2 - t^2)"""
    o={}
    for (i,k,m,p,q),v in a.items(): _add(o,(i,k,m+1,p,q),2*i*v-2*k*v);_add(o,(i+2,k,m+2,p,q),-16*m*v);_add(o,(i,k+2,m+2,p,q),16*m*v);_add(o,(i+1,k,m+1,p+1,q),2*v);_add(o,(i,k+1,m+1,p,q+1),-2*v)
    return {k:v for k,v in o.items() if v}
def dy(a):
    """d/dy: s_y = 2 h t , t_y = 2 h s , h_y = -32 h^3 s t"""
    o={}
    for (i,k,m,p,q),v in a.items():
        if i: _add(o,(i-1,k+1,m+1,p,q),2*i*v)
        if k: _add(o,(i+1,k-1,m+1,p,q),2*k*v)
        _add(o,(i+1,k+1,m+2,p,q),-32*m*v);_add(o,(i,k+1,m+1,p+1,q),2*v);_add(o,(i+1,k,m+1,p,q+1),2*v)
    return {k:v for k,v in o.items() if v}
def lin(*c):
    o={}
    for g,a in c:
        for k,v in a.items(): _add(o,k,g*v)
    return {k:v for k,v in o.items() if v}
def ymul(a): return {(i+1,k+1,m,p,q):2*v for (i,k,m,p,q),v in a.items()}                    # y = 2 s t
u1,u2=dy(L),lin((-1,dx(L)));S12=lin((.5,dy(u1)),(.5,dx(u2)));W=lin((1,dx(u2)),(-1,dy(u1)))

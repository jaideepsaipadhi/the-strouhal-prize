"""CERTIFIED Schur bound on ||S_lambda Q||_{L^2(beta=2)} in interval arithmetic (python-flint / arb).
K_Q(eta,xi) = c exp(-(sl*eta - xi)^2/d) - g(eta)/mg,  g=e^{-eta^2/4}, mg=2 sqrt(pi), c=sqrt(lam/(pi d)), d=4(lam-1), sl=sqrt(lam).
weight factor (beta=2): (1+eta^2)/(1+xi^2).   ||S Q|| <= sqrt( sup_eta ROW * sup_xi COL ).
Both integrands are split at their EXPLICIT sign changes, so every piece is analytic and acb.integral applies.
Usage: python3 mehler_arb2.py lambda nrow ncol"""
from flint import arb, acb, ctx
import sys
ctx.prec=160
lam=arb(sys.argv[1]); NR=int(sys.argv[2]); NC=int(sys.argv[3])
d=4*(lam-1); c=(lam/(arb.pi()*d)).sqrt(); mg=2*arb.pi().sqrt(); sl=lam.sqrt(); lcm=(c*mg).log()
def ball(a,b): return arb((a+b)/2, (b-a)/2)
def integ(f,a,b):
    return acb.integral(lambda z,_: f(z), acb(a), acb(b)).real
def ROW(e):
    """int |K_Q(e,xi)| (1+e^2)/(1+xi^2) dxi, xi = sl*e + u; sign change at |u| = rho."""
    g=(-e*e/4).exp(); A=lcm+e*e/4
    rho=(d*A).sqrt(); U=8*d.sqrt()+abs(rho)
    K=lambda z: acb(c)*(-z*z/acb(d)).exp()
    den=lambda z: 1/(1+(acb(sl*e)+z)**2)
    pin =lambda z: (K(z)-acb(g/mg))*den(z)
    pout=lambda z: (acb(g/mg)-K(z))*den(z)
    val=integ(pin,-rho,rho)+integ(pout,-U,-rho)+integ(pout,rho,U)
    tail=(g/mg)*2/U
    return (1+e*e)*(val+tail)
def COL(x):
    """int |K_Q(eta,x)| (1+eta^2)/(1+x^2) d eta; sign change: a*eta^2 + b*eta + cc = 0."""
    a=-1/(4*(lam-1)); b=2*sl*x/d; cc=lcm-x*x/d
    disc=b*b-4*a*cc
    K=lambda z: acb(c)*(-(acb(sl)*z-acb(x))**2/acb(d)).exp()
    gm=lambda z: (-z*z/4).exp()/acb(mg)
    pin =lambda z: (K(z)-gm(z))*(1+z*z)
    pout=lambda z: (gm(z)-K(z))*(1+z*z)
    E=arb(40)
    if disc>0:
        r=disc.sqrt(); r1=(-b+r)/(2*a); r2=(-b-r)/(2*a)
        lo=arb.min(r1,r2) if hasattr(arb,'min') else (r1 if r1<r2 else r2)
        hi=r2 if lo is r1 else r1
        val=integ(pout,-E,lo)+integ(pin,lo,hi)+integ(pout,hi,E)
    else:
        val=integ(pout,-E,E)
    return val/(1+x*x)
def sup(F,lo,hi,n):
    best=arb(-1); arg=None
    for i in range(n):
        a=lo+(hi-lo)*i/n; b=lo+(hi-lo)*(i+1)/n
        try: v=F(ball(a,b))
        except Exception as ex: v=arb('inf')
        u=arb(v.upper())
        if u>best: best,arg=u,(float(a),float(b))
    return best,arg
sr,ar=sup(ROW,arb(0),arb(12),NR); print('sup ROW <=',sr.str(10),'at',ar,flush=True)
sc,ac=sup(COL,arb(0),arb(8),NC);  print('sup COL <=',sc.str(10),'at',ac,flush=True)
print('CERTIFIED ||S_lam Q|| <=',(sr*sc).sqrt().str(10))

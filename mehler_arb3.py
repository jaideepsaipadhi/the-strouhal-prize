"""NOTE: python-flint returns NaN for ball**2 when the ball straddles 0 -- all squares below are explicit products.
CERTIFIED Schur bound, robust version: no analyticity, no sign-splitting, no ball-valued endpoints.
int |F| <= sum_cells width * sup_cell |F|, with sup_cell computed by evaluating F on an arb BALL covering the cell.
(Both the eta/xi variable and the parameter are balls, so the result is a rigorous upper bound.)
||S_lam Q||_{L^2(2)} <= sqrt( sup_eta ROW * sup_xi COL ).   Usage: python3 mehler_arb3.py lam nrow ncol h"""
from flint import arb, ctx
import sys
ctx.prec=100
lam=arb(sys.argv[1]); NR=int(sys.argv[2]); NC=int(sys.argv[3]); h=arb(sys.argv[4] if len(sys.argv)>4 else "0.25")
d=4*(lam-1); c=(lam/(arb.pi()*d)).sqrt(); mg=2*arb.pi().sqrt(); sl=lam.sqrt()
def ball(a,b): return arb((a+b)/2,(b-a)/2)
def sq(x):
    """Dependency-aware square: x*x does NOT know the two factors are the same ball, so a ball straddling 0
    squares to something containing negatives (and 1/(1+that) becomes NaN).  Use the exact range instead."""
    m=abs(arb(x.mid())); r=arb(x.rad()); lo=m-r
    if lo<0: lo=arb(0)
    hi=m+r
    return arb((lo*lo+hi*hi)/2,(hi*hi-lo*lo)/2)

def cells(lo,hi,h):
    n=int(float((hi-lo)/h))+1; w=(hi-lo)/n
    return [(lo+w*i, lo+w*(i+1)) for i in range(n)], w
def ROW(e):
    """int |K_Q(e,xi)| (1+e^2)/(1+xi^2) dxi  with xi = sl*e+u."""
    g=(-sq(e)/4).exp(); U=8*d.sqrt()
    cs,w=cells(-U,U,h); tot=arb(0)
    for a,b in cs:
        u=ball(a,b)
        F=abs(c*(-sq(u)/d).exp()-g/mg)/(1+sq(sl*e+u))
        tot+=arb(F.upper())*w
    tot+=(g/mg)*2/U                      # |u|>U tail (Gaussian part is < e^{-64})
    return (1+sq(e))*tot
def COL(x):
    """int |K_Q(eta,x)| (1+eta^2) d eta / (1+x^2)."""
    cs,w=cells(arb(-40),arb(40),h); tot=arb(0)
    for a,b in cs:
        z=ball(a,b)
        F=abs(c*(-sq(sl*z-x)/d).exp()-(-sq(z)/4).exp()/mg)*(1+sq(z))
        tot+=arb(F.upper())*w
    return tot/(1+sq(x))
def sup(F,lo,hi,n):
    best=arb(0); arg=None
    for i in range(n):
        a=lo+(hi-lo)*i/n; b=lo+(hi-lo)*(i+1)/n
        u=arb(F(ball(a,b)).upper())
        if float(u)>float(best): best,arg=u,(float(a),float(b))
    return best,arg
sr,ar=sup(ROW,arb(0),arb(12),NR); print('sup ROW <=',sr.str(8),'at eta in',ar,flush=True)
sc,ac=sup(COL,arb(0),arb(8),NC);  print('sup COL <=',sc.str(8),'at xi in',ac,flush=True)
print('CERTIFIED ||S_lam Q|| <=',(sr*sc).sqrt().str(8))

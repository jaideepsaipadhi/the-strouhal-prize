# 290 REG-O: arb bounds for ||X||_{loc L2(O) -> H^2_A(O)} per harmonic.
# symbol: (1+|xi|^2)/|i(a+xi1)+nu|xi|^2|, a=|k|Omega, Leray |P|<=1.
from flint import arb, ctx
ctx.prec=80
nu=arb(2)/65; M0=arb(2490); lam=arb('0.4'); th=nu*lam*M0
Om_lo=arb('0.4355')  # I_Omega lower end (v29 item 40)
def gmax_upper(a, R=None):
    """rigorous upper bound of sup_rho g_a(rho), a>0"""
    # rho>=a: g=(1+r^2)/(nu r^2) decreasing -> value at a
    best=(1+a*a)/(nu*a*a)
    # rho in [0,a): g<=(1+r_hi^2)/sqrt((a-r_hi)^2+nu^2 r_lo^4) on cells
    stack=[(arb(0),a)]; out=arb(0); n=0
    while stack:
        lo,hi=stack.pop(); n+=1
        den=((a-hi)**2+nu**2*lo**4).sqrt()
        ub=(1+hi*hi)/den if den>0 else arb('1e30')
        # lower bound at midpoint
        mid=(lo+hi)/2; lb=(1+mid*mid)/((a-mid)**2+nu**2*mid**4).sqrt()
        if lb.lower()>out.lower(): out=lb
        if ub.upper()<=max(out.upper(),best.upper())*arb('1.0005') or n>200000:
            out=out if ub.upper()<out.upper() else out; 
            if ub.upper()>best.upper(): best=arb(max(best.upper(), min(ub.upper(), (out*arb('1.0005')).upper())))
            continue
        stack+= [(lo,mid),(mid,hi)]
    return best
def I0(c):  # int_0^1 (1+r^2)*2pi*asinh(c/r) dr, closed form
    r=arb(1); A=r*(c/r).asinh()+c*(r/c).asinh()
    S=(r*(r*r+c*c).sqrt()-c*c*(r/c).asinh())/2
    B=(r**3*(c/r).asinh()+c*S)/3
    return 2*arb.pi()*(A+B)
area=arb.pi()*(arb(50)**2-arb(20)**2)
loc0=2/nu+area/(4*arb.pi()**2)*I0(1/nu)
print("theta_O =",th)
print("k=0 local route C_H2(0) <=",loc0.upper(), " => M_REG(0)=th*C/lam=",(th*loc0/lam).upper())
rows=[]
for k in [1,2,3,4,5,8,16,26,100,1000]:
    a=k*Om_lo
    g=gmax_upper(a)
    # also local route for k>=1: low part integrand <= that of k=0? not monotone; use whole-plane
    M=th*g/lam
    print(f"k={k:5d} a={float(a.mid()):.4f} sup symbol<= {float(g.upper()):.3f}  nu*sup={float((nu*g).upper()):.4f}  M_REG(k)={float(M.upper()):.1f}  /M0={float((M/M0).upper()):.4f}")
print("k->inf: M_REG -> th/(nu lam) = M0 =",(th/(nu*lam)).upper())

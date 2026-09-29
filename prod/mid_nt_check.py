# mid_nt_check.py -- few-second symbolic/closed-form checks for MID_NORMTRANSFER.md (no orbit data)
import sympy as sp, math
x,ph,a=sp.symbols('x phi a',real=True)
ok=True
for n in range(0,7):
    C=sp.gegenbauer(n,2,x); h=sp.integrate(C**2*(1-x**2)**sp.Rational(3,2),(x,-1,1))
    ok&= sp.simplify(h-sp.pi*(n+1)*(n+3)/8)==0
    g=C*(1-x**2)**sp.Rational(3,2); U=sp.chebyshevu(n+1,x)
    ok&= sp.simplify(sp.diff(g,x)+sp.Rational((n+1)*(n+3),2)*(1-x**2)**sp.Rational(1,2)*U)==0
    ok&= sp.simplify(C.subs(x,1)-sp.Rational((n+1)*(n+2)*(n+3),6))==0
print("gegenbauer h_n, Rodrigues g'=-(p_n/2)sqrt(1-x^2)U_{n+1}, C_n(1):",ok)
for p,claim in [(1,1),(2,sp.Rational(3,2)),(3,sp.Rational(5,2)),(5,sp.Rational(63,8))]:
    avg=sp.integrate(sp.expand((1-a*sp.cos(ph))**p),(ph,0,2*sp.pi))/(2*sp.pi)
    print("avg Th^%d ="%p,sp.expand(avg)," at a=1:",avg.subs(a,1),"claim<=",claim)
def consts(R,N,M,rx=1.0,rf=1.0):
    L=math.log(R); dmin=0.25/math.sqrt(R)
    cm=lambda m:5/8+33/32*(4+6*abs(m)+2.5*m*m)
    SgradPhi=sum(rx**n*rf**abs(m)*2*math.sqrt(2)/(math.pi*math.sqrt(L))*math.sqrt(126/L**2+cm(m)/((n+1)*(n+3)))
                 for n in range(N+1) for m in range(-M,M+1))
    SPhi=sum(rx**n*rf**abs(m)*(R/math.pi)*math.sqrt(63/(L*(n+1)*(n+3))) for n in range(N+1) for m in range(-M,M+1))
    area=math.sqrt(math.pi*(R*R-1))
    gx=math.sqrt(4*math.pi*L)*2/L; gf=math.sqrt(33/16*math.pi*L/math.sqrt(dmin*(2-dmin)))
    k0W1=9; k0W2=max(18,(1+R)/R+8*(1+R)/math.sqrt(R))
    return dict(R=R,N=N,M=M,L=round(L,4),SgradPhi=SgradPhi,SPhi=SPhi,area=area,grad_xi=gx,grad_phi=gf,W1=k0W1,W2=k0W2)
for R,N,M in [(100,40,30),(100,64,40),(25,32,24)]:
    print({k:(round(v,4) if isinstance(v,float) else v) for k,v in consts(R,N,M).items()})

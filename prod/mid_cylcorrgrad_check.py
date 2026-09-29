# mid_cylcorrgrad: tiny float sanity check of Lemma HG / HV constants (seconds).
import mpmath as mp
mp.mp.dps=30
nu=mp.mpf('0.04'); a=1/(2*nu)
def segura_ok():
    bad=0
    for m in range(0,61):
        for z in [0.5,1,5,20,100,312.5,1000]:
            q=mp.besselk(m+1,z)/mp.besselk(m,z); ub=(m+0.5+mp.sqrt((m+0.5)**2+z**2))/z
            if not q<ub: bad+=1
    return bad
print("Segura upper-bound violations:",segura_ok())
def consts(R):
    z=a*R; c8=1-1/(8*z)
    M=max(mp.sqrt(d)*(1+d)*mp.e**(-a*d) for d in mp.linspace(0,1,20001))
    B=a*mp.sqrt(2*R)*(1+1/mp.mpf(R))*M/c8
    CH=mp.sqrt(1+R)/c8
    out=[]
    for m in [0,1,5,24,25,50]:
        dm=(m+0.5)/z+(m+0.5)**2/(2*z*z)
        A=(1+R)*a*dm/c8
        q=1+dm
        out.append((m,float(A),float(q),float(A+B*q),float(CH*mp.sqrt((1+q)**2+q**2)/2)))
    return float(M),float(B),float(CH),out
for R in [25,50]:
    print(R,consts(R))
print("harm", float(mp.sqrt(26*51)), float(mp.sqrt(26*51)/(2*mp.pi*25)))
# direct grid check of sup W^2|grad g_m| at R=25 for a few m
R=25; z=a*R
def gradg(m,r,th):
    E=mp.e**(a*r*mp.cos(th)-z)/mp.besselk(m,z)
    Dp=a*E*(mp.besselk(m,a*r)-mp.besselk(m+1,a*r)*mp.expj(th))
    Dm=a*E*(mp.besselk(m,a*r)-mp.besselk(abs(m-1),a*r)*mp.expj(-th))
    return mp.sqrt((abs(Dp)**2+abs(Dm)**2)/2)
for m in [0,1,24]:
    best=0
    for r in [25,26,30,40,80,200,1000]:
        for th in mp.linspace(0,mp.pi,241):
            d=r-r*mp.cos(th); W2=(1+r)*(1+d)
            best=max(best,W2*gradg(m,r,th))
    print("m",m,"grid sup W^2|grad g_m| =",float(best))

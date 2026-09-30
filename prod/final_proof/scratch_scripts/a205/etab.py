# 205 §3: c(C_tau) and the eta_b / b0 minimisation of 199 §5, in arb. C_tau = (1+delta_p)*1.931 + 0.02 (zero-trace model).
from flint import arb, ctx
ctx.prec=80
s=arb(200)**-0.5; Cmv=arb('8.4654'); bA=arb('5.00027')
def up(x): return float(arb(x.upper()).mid())
def P(eta,c):
    m=arb('0.04')*eta**2+arb('0.4')-1-bA*eta*(-eta**2/4).exp()-c
    if not m.lower()>0: return None,None,None
    Mf=((1-(-2*m).exp())/(2*m)).sqrt()/(1-(-m).exp())
    return (arb('0.2')*eta**2).exp()*Mf, m, Mf
print('delta_p  C_tau   c      eta_b*  m      Mf     e^{.2eta^2}Mf   x C_mv(8.465)')
for dp in ['0.0457','0.26','0.5','1','2','2.6','3','5','8.9','10','20','31']:
    Ct=(1+arb(dp))*arb('1.931')+arb('0.02'); c=s*(arb('1.931')+arb('2.007')+Ct)
    best=None
    for i in range(4000,14001,5):
        eta=arb(i)/1000; p,m,Mf=P(eta,c)
        if p is None: continue
        if best is None or p.upper()<best[0].upper(): best=(p,eta,m,Mf)
    p,eta,m,Mf=best
    print('%6s %7.3f %6.4f %6.3f %6.4f %6.3f %10.1f %12.4g'%(dp,up(Ct),up(c),float(eta.mid()),up(m),up(Mf),up(p),up(p*Cmv)))

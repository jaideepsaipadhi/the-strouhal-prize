# 212 §2: eps_ell (window norms, even flux-free class n>=2 after the mass projection) with Re65 c_h and m3 split. arb.
from flint import arb, ctx
ctx.prec=100
nu=arb(2)/65; R0=arb(200); q=nu/R0; c2=arb(12).sqrt()/2; c4=arb(360).sqrt()/4
def up(x): return float(arb(x.upper()).mid())
Gw=arb('1.8364')  # Gamma_win from 205 eell.py (IND grid sup)
for lab,ch,a3,b3 in [('consistent',arb('1.23463'),arb('20.769'),arb('11.253')),('conservative',arb('1.25000'),arb('21.105'),arb('11.329'))]:
  for dt in ['1']:
    Dt=arb(dt)
    base=q*((1+c4)*(Dt+ch)+1+c4*(a3+b3*Dt)); lam=q*(1+2*c2+c4)
    print('%-12s D_tau=%sD: eps_ell/D <= %.5f + %.5f*lambda  [S_tau %.5f, S %.6f, m3 %.5f]  Neumann eps*Gw = %.4f + %.5f*lambda'%(
      lab,dt,up(base),up(lam),up(q*(1+c4)*(Dt+ch)),up(q),up(q*c4*(a3+b3*Dt)),up(base*Gw),up(lam*Gw)))
  print('   general: eps_ell <= %.4e D_tau + %.4e D + %.4e D_L'%(up(q*((1+c4)+c4*b3)),up(q*((1+c4)*ch+1+c4*a3)),up(q*(1+2*c2+c4))))

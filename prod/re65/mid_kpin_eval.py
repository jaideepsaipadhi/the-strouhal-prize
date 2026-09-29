# mid_kpin: interval upper bounds of C_omega (mid_vtrace Thm V formula, copied verbatim from mid_vtmono_interval.py)
# evaluated at tau = kk*Om_lo  (Lemma M: C_omega decreasing in tau => safe for all |k|>=kk, all Omega>=Om_lo).
from mpmath import iv
iv.prec=80
nu=iv.mpf('0.04'); pi=iv.pi
def Civ(R,M,tau,L):
    R=iv.mpf(R); M=iv.mpf(M); L=iv.mpf(L)
    d=iv.mpf('0.25')/iv.sqrt(R)
    G0=iv.sqrt(2*pi); G1=G0*(d*(2-d))**iv.mpf(-0.25)*M
    L0=G0*iv.sqrt(R*L/3+L*L/12)
    D=iv.sqrt(G0**2*(R/L+iv.mpf(0.5))+G1**2*L/(3*R))
    q=iv.sqrt(2/tau+1/(nu*tau**2))
    S=(tau*L0+D)*q+iv.sqrt(nu)*D
    return (S*(iv.sqrt(nu)+q)+nu*D+L0)/tau
for R,M in [(100,30),(25,24)]:
  for kk in [28,32,37,44,52]:
    for Om in ['0.3825','0.38','0.37','0.35']:
      tau=kk*iv.mpf(Om)
      Ls=[10**(e/200) for e in range(-600,600)]
      L=min(Ls,key=lambda L:float(Civ(R,M,tau,L).b)); L=float('%.4g'%L)
      print(R,M,kk,Om,"L=%g"%L,"C_om<=",iv.nstr(Civ(R,M,tau,L).b,8))

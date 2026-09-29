# Directed-rounding (mpmath.iv) upper bounds for C_omega(k,R,M,L) of mid_vtrace Thm V.
# Any fixed L>0 gives a valid bound (C_omega = inf_L); L taken from a float scan, then evaluated in intervals.
import math
from mpmath import iv, mpf
iv.prec=80
nu=iv.mpf('0.04'); Om=iv.mpf('0.3825'); pi=iv.pi
def Civ(R,M,k,L):
    R=iv.mpf(R); M=iv.mpf(M); L=iv.mpf(L)
    d=iv.mpf('0.25')/iv.sqrt(R); tau=abs(k)*Om
    G0=iv.sqrt(2*pi); G1=G0*(d*(2-d))**iv.mpf(-0.25)*M
    L0=G0*iv.sqrt(R*L/3+L*L/12)
    D=iv.sqrt(G0**2*(R/L+iv.mpf(0.5))+G1**2*L/(3*R))
    q=iv.sqrt(2/tau+1/(nu*tau**2))          # = sqrt(2*gamma/tau)
    S=(tau*L0+D)*q+iv.sqrt(nu)*D
    return (S*(iv.sqrt(nu)+q)+nu*D+L0)/tau
def Cf(R,M,k,L):
    x=Civ(R,M,k,L); return float(x.b)
for R,M in [(100,30),(25,24)]:
  for k in [25,28,30,32,36]:
    Ls=[10**(e/200) for e in range(-600,600)]
    L=min(Ls,key=lambda L:Cf(R,M,k,L)); L=float('%.4g'%L)
    x=Civ(R,M,k,L)
    print(R,M,k,"L=%g"%L,"C_om in [%s, %s]"%(iv.nstr(x.a,12),iv.nstr(x.b,12)))

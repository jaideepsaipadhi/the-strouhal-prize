# asm_bout: closed-form evaluation of the cylinder-reach bound (ASM_BOUT.md sec.4) and wake-deficit constant (sec.3). Seconds.
from mpmath import mp, quad, sqrt, pi, inf, exp
mp.dps=20
beta=6.25; rho=25; CPhi=18.19
# angular bound for r>=rho: A=2*phi0/(1+1.8r) with phi0=pi/sqrt(r) (uses 1+cos>=1.8 for phi<=pi/5); B=2*pi/(4 beta sqrt r)/(1+r)
f=lambda r: r/(r-1)/(1+r)*(2*(pi/sqrt(r))/(1+1.8*r) + 2*pi/(4*beta*sqrt(r))/(1+r))
I=quad(f,[rho,inf]); tail=2*pi*quad(lambda r: exp(-beta*(r-2))/(r-1),[rho,inf])
print("I_cyl=",I+tail," eps_cyl=CPhi*I=",CPhi*(I+tail))
# wake deficit amplitude F/sqrt(4 pi nu), F=C_D*D/2 with D=2
nu=0.04
for CD in (1.3,1.4,1.5): print("C_D",CD," W|u-1| axis limit =", CD/sqrt(4*pi*nu))

"""hk_split.py -- 173 (item 9 recheck): Thm 119-U a_k at the R2=100 layout (rho_b=34.7, S1=[37,50]) with
Pi = Pi_S from 172 (Dirichlet edge for |k|>=120, c_A=5.693) vs the withdrawn DtN Pi_S (c_A=5.26), and the
route-R3 loss (138 s3r_sigma form) with y = sup_{k>=120} a_k.  FLOAT, IND (proxy sups as 119/138)."""
import math
exec(open('hk_bound.py').read().split('for (ell,gap,lab)')[0])
RB, RCP, RC, R2 = 34.7, 37.0, 50.0, 100.0
ell = math.log(RC/RCP); gap = math.log(RCP/RB); rhoc = RC
g = math.sqrt(1 - (RCP/RC)**2)
def PiS(k, r0, r1, cA, dirichlet):
    N = 1 + k*Om*r0 + Cbar*r1 + Gbar*r0; Tr = math.sqrt(2*r1*cA*N/nu + r1*r1)
    return (nu*1.0001/RCP + nu*(RC/R2)/math.sqrt(R2 - 1))*Tr if dirichlet else nu*g/RCP*Tr
def a_k(k, cA, dirichlet):
    P = max(1, ell/math.pi); c1 = 1.5/ell; c2 = 4.0/ell**2; best = None
    for i in range(1, 4000):
        s = i*0.01; r = rho(k, s)
        if r is None: continue
        r0, r1 = r
        cu = (2*U1*c1 + nu*(c2 + c1)*3)/rhoc; cg = (2 + math.sqrt(2))*nu*c1/rhoc
        psi = c1*P*(k*Om*r0 + (U1*(c2 + c1) + G1*c1 + nu*8/ell**3)/rhoc*r0)
        Pi = PiS(k, r0, r1, cA, dirichlet)
        pres = c1*P*(math.exp(-gap) + Cbar*r1 + Gbar*r0 + Pi)
        tot = cu*r0 + cg*r1 + psi + pres
        if best is None or tot < best[0]: best = (tot, psi, pres, Pi)
    return best
import numpy as np
ths = np.geomspace(1e-3, 1e3, 4000)
def best(A3):   # 138 s3r_sigma.best with Lam = eta = 1
    ph = [max(1, t)*A3(t)**2*max(1, t) for t in ths]; f1 = min(max(1, t)*(1 + 1/t)**2*max(1, t) for t in ths)
    return f1/min(ph)
def R3loss(y, rR=0.073): return best(lambda t: (1 + y) + (1 + rR)/t)
print(f"layout: ell={ell:.4f} gap={gap:.4f} (1.5/l)P={1.5/ell:.3f}  floor (1.5/l)P e^-gap = {1.5/ell*math.exp(-gap):.3f}")
ys = {}
for lab, cA, dr in (("DtN (withdrawn)", 5.26, False), ("Dirichlet (172)", 5.693, True)):
    print(f"\n{lab}:   k      a_k     psi     pres    Pi_S")
    mx = 0
    for k in (120, 150, 200, 300, 400, 1000, 1e4):
        b = a_k(k, cA, dr); mx = max(mx, b[0])
        print(f"          {k:>6}  {b[0]:6.3f}  {b[1]:6.3f}  {b[2]:6.3f}  {b[3]:.3e}")
    ys[lab] = mx; print(f"   sup_(k>=120) a_k = {mx:.3f}")
print("\nR3 loss (138 best, rho_R' = 0.073 carried from k = 2, d = 0):")
for y in (1.03, 9.65, 10.8, 23.4, 48.9): print(f"  y = {y:5.2f}: {R3loss(y):.4f}")

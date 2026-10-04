"""s3w_wallp.py -- 127 part 2, operator form: Pi_S(k) := ||grad pi_k||_{L2(S1)}/||f|| for the boundary-vorticity pressure
of u = C_k f (119-S), via Lemma 127-P (ring decay) + Lemma 127-T (trace):
  Pi_wall <= nu*gam/rc'            * Tr,   Pi_edge <= nu*gam*(rc/R_D)/sqrt(R_D-1) * Tr   (needs R_D >= sqrt2*rc)
  Tr := sqrt(2*rho1*cA*N_k/nu + rho1^2),  N_k := nu||Au||/||f|| <= 1 + k*Om*rho0 + Cbar*rho1 + Gbar*rho0  (119-U)
rho0, rho1 from 85 Lemma 3 (global split, PROXY sups) exactly as hk_bound.py.  FLOAT.  <5 s."""
import math, sys
import io, contextlib
_src = open('hk_bound.py').read().split('for (ell,gap,lab)')[0]   # import defs only (hk_bound.py untouched)
_ns = {}; exec(_src, _ns); rho, Om, nu, Cbar, Gbar = (_ns[k] for k in ('rho', 'Om', 'nu', 'Cbar', 'Gbar'))
rcp, rc = 2885.0, 1e4
print(" k   | rho0      rho1     N_k    | Tr(cA=1)  Tr(cA=5.26) | Pi_wall(cA=5.26)  Pi_edge(R_D=1.5rc)  Pi_edge(R_D=2rc) | vs 119 crude pi-piece")
for k in (120, 200, 400, 1000, 1e4):
    bestv = None
    for i in range(1, 4000):
        s = i*0.01; r = rho(k, s)
        if r is None: continue
        r0, r1 = r; N = 1 + k*Om*r0 + Cbar*r1 + Gbar*r0
        v = (r0, r1, N)
        T5 = math.sqrt(2*r1*5.26*N/nu + r1*r1)
        if bestv is None or T5 < bestv[-1]: bestv = (r0, r1, N, math.sqrt(2*r1*N/nu + r1*r1), T5)
    r0, r1, N, T1, T5 = bestv
    gam = 1/(1 - 1**-2 if False else 1.0)
    Pw = nu*1.0001/rcp*T5
    Pe = [nu*1.0001*(rc/(f*rc))/math.sqrt(f*rc - 1)*T5 for f in (1.5, 2.0)]
    crude = math.sqrt(5.26**2 - 1)*N
    print(f"{k:>6} | {r0:.2e} {r1:.2e} {N:6.2f} | {T1:8.2f} {T5:8.2f} | {Pw:.2e}  {Pe[0]:.2e}  {Pe[1]:.2e} | {crude:.2f}  (x{crude/(Pw+Pe[0]):.1e})")

"""hk_assembly.py -- 175: a_k at the R2=100 layout after route (a): Lemma 174-A applied to the CORE part of (f - Nu),
plus Lemma V (weighted-vorticity decay across the gap) and V' (transport of the potential field). FLOAT, IND (proxy sups
C=1.2, G=12 as 119/173; ring sups U1=1.05, G1=0.02).
  a_k <= A (1 + C rho1 + G rho0)               [174-A on the core data f - 1_core Nu; psi- and q-pieces orthogonal]
       + (1.5/l) Pi_S(k)                        [172, Dirichlet edge]
       + V_k + V'_k + c_u rho0 + c_g rho1       [119-U commutator terms unchanged]
  V'_k = (1.5/l) (U1/rho_c' + G1) / |lam|       [N(grad q_f)/lam on S1, per unit ||grad q_f|| <= 1]
  V_k  = (1.5/l) * 2 * |k| Om rho0 * exp(-sigma d)  [vortical part: crude size times the weighted-energy decay]
  sigma(k): largest sigma with b0 rho0 + b1 rho1 <= 1/2, b0 = sigma C + nu sigma^2 + nu sigma (1/rho_b + 1/delta), b1 = 2 nu sigma,
            smooth bump weight psi (slope 1, ramps of width delta = 1), d = rho_c' - rho_b."""
import math, numpy as np
exec(open('hk_bound.py').read().split('for (ell,gap,lab)')[0])
RB, RCP, RC, R2 = 34.7, 37.0, 50.0, 100.0; ell = math.log(RC/RCP); c1 = 1.5/ell; d = RCP - RB; A = 2.3409
ths = np.geomspace(1e-3, 1e3, 4000)
def best(A3):
    ph = [max(1, t)*A3(t)**2*max(1, t) for t in ths]; f1 = min(max(1, t)*(1 + 1/t)**2*max(1, t) for t in ths); return f1/min(ph)
def PiS(k, r0, r1):
    N = 1 + k*Om*r0 + Cbar*r1 + Gbar*r0; Tr = math.sqrt(2*r1*5.693*N/nu + r1*r1)
    return (nu*1.0001/RCP + nu*(RC/R2)/math.sqrt(R2 - 1))*Tr
def sig(r0, r1, delta=1.0):
    lo, hi = 0.0, 1e4
    for _ in range(200):
        s = (lo + hi)/2; b0 = s*Cbar + nu*s*s + nu*s*(1/RB + 1/delta); b1 = 2*nu*s
        (lo, hi) = (s, hi) if b0*r0 + b1*r1 <= 0.5 else (lo, s)
    return lo
print(" k      rho0     rho1   | A(1+Cr1+Gr0)  PiS-term  sigma   V_k      V'_k     comm   |  a_k    (119-U crude)")
ys = []
for k in (120, 150, 200, 300, 400, 1000, 3000, 1e4, 1e5):
    bestk = None
    for i in range(1, 4000):
        s = i*0.01; rr = rho(k, s)
        if rr is None: continue
        r0, r1 = rr
        pot = A*(1 + Cbar*r1 + Gbar*r0); pi = c1*PiS(k, r0, r1); sg = sig(r0, r1)
        V = c1*2*k*Om*r0*math.exp(-sg*d); Vp = c1*(U1/RCP + G1)/(k*Om)
        cu = (2*U1*c1 + nu*(4/ell**2 + c1)*3)/RC; cg = (2 + math.sqrt(2))*nu*c1/RC
        tot = pot + pi + V + Vp + cu*r0 + cg*r1
        if bestk is None or tot < bestk[0]: bestk = (tot, r0, r1, pot, pi, sg, V, Vp, cu*r0 + cg*r1)
    t, r0, r1, pot, pi, sg, V, Vp, cm = bestk; ys.append(t)
    print(f"{k:>7} {r0:.2e} {r1:.2e} | {pot:8.3f}   {pi:7.3f}  {sg:6.2f}  {V:.2e} {Vp:.2e} {cm:.3f} | {t:6.3f}")
print(f"sup_(k>=120) a_k = {max(ys):.2f}  -> R3 loss {best(lambda t: (1 + max(ys)) + 1.073/t):.4f};  k>=1000 only: y = {max(ys[5:]):.2f} -> {best(lambda t: (1 + max(ys[5:])) + 1.073/t):.4f}")

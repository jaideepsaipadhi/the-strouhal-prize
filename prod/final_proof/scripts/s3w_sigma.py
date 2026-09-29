"""s3w_sigma.py -- 127 part 1: the Z2 cost of the transparent 3rd-order parametrix A3 = A(I-E+E^2) (E^3=0, 117-T').
FLOAT, IND inputs (116 table: P0 = x*y, y = a (c->e floor), x = P0/a).  <2 s.
Normalisation ||A_c|| = ||A_e|| = ||Xhat|| = 1.  Data norm max(|c|, th|e|); X-space output UNweighted.
Figure of merit (NK):  Phi(th) = L_th * ||A3||_th^2 * Y_th,  L_th = max(1, th*Lam), Y_th = max(1, th*eta)
(Lam = exterior/core Lipschitz ratio of DF, eta = ||F_e||/||F_c||), relative to the plain first-order value
Phi_1 := ||A||_{th=1}^2 = 4 (Lam = eta = 1).  tau_eff := min_th Phi_first / min_th Phi  (loss vs the plain first-order A at the SAME Lam, eta)  (116's tau was 1/sigma3^2).
Routes for ||A3||_th:
 R0 116  : ||A||_th * sigma3(th), sigma3 = ||[[1,-x],[-y,1+r]]||_th (theta also on OUTPUT) -- the 116 majorant
 R1 split: (1 + x/th) + (y + (1+r)/th)             (output unweighted; no identity used)
 R2 T-id : (1+y)(1 + x/th) + 1/th                  (A_e Y = -D1 C, A_e YX = -D1 C X  : Lemma 127-A)
 R3 exact: (1+y) + (1+rhoR)/th                     (A3 = DF^-1 = C^T; e-column = Xhat - reflection R, Lemma 127-A(iii))
r = ||YX||: 'P0' (product majorant) or Lemma 127-Y: r <= y*rhoR*(rho0/rc')^2  (inner-edge reflection, m>=1 potential)."""
import numpy as np
ths = np.geomspace(1e-2, 1e6, 2001)
rows = {1: (47.9, 0.736), 2: (11.0, 0.736), 4: (5.15, 0.736), 16: (2.14, 0.736)}
bord = {'unfixed': 0.736, 'M=2': 0.044}
rho0, rcp, rhoR = 20.0, 2885.0, 1.0
def s116(x, y, r, th): return max(1 + x/th, th*y + 1 + r)
def A3(route, x, y, r, th):
    if route == 'R0': return (1 + 1/th)*s116(x, y, r, th)
    if route == 'R1': return (1 + x/th) + (y + (1 + r)/th)
    if route == 'R2': return (1 + y)*(1 + x/th) + 1/th
    if route == 'R3': return (1 + y) + (1 + rhoR)/th
def best(route, x, y, r, Lam, eta):
    ph = [max(1, t*Lam)*A3(route, x, y, r, t)**2*max(1, t*eta) for t in ths]
    f1 = min(max(1, t*Lam)*(1 + 1/t)**2*max(1, t*eta) for t in ths)   # first-order A, same (Lam, eta)
    i = int(np.argmin(ph)); return f1/ph[i], ths[i]
print("116 check: sigma3 at optimal theta (Pi_c=0, r=P0):", {k: round(min(s116(P/a, a, P, t) for t in ths), 2) for k, (P, a) in rows.items()})
print("   closed form sigma3 = min_th max(1+x/th, th*y+1+r):  r=P0 -> ~1+sqrt(P0)+P0 regime; r->0 -> 1+sqrt(P0)")
print("   with Lemma 127-Y r = y*rhoR*(rho0/rc')^2 =", 0.736*rhoR*(rho0/rcp)**2)
print("   sigma3 (r from 127-Y):", {k: round(min(s116(P/a, a, a*rhoR*(rho0/rcp)**2, t) for t in ths), 3) for k, (P, a) in rows.items()})
for Lam, eta in [(1, 1), (0.1, 0.1), (1e-2, 1e-3), (1, 1e-3)]:
    print(f"\n=== Lam={Lam} eta={eta}: tau_eff (theta*)  [116's tau(m=3,unfixed,k=1) = 3.2e-4 ; tau=1 is first-order cost] ===")
    for k, (P, a0) in rows.items():
        cells = []
        for bn, a in bord.items():
            x = P/0.736; y = a; P0 = x*y
            for route in ('R0', 'R1', 'R2', 'R3'):
                for rl, r in (('P0', P0), ('127Y', y*rhoR*(rho0/rcp)**2)):
                    if route in ('R2', 'R3') and rl == 'P0': continue
                    t, th = best(route, x, y, r, Lam, eta); cells.append(f"{bn[:3]}{route}{'' if route in ('R2','R3') else '/'+rl}={t:.2e}")
        print(f" k={k:2d} P0={P:5.2f} | " + " ".join(cells))

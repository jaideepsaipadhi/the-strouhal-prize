# sympy (exact) check of the 307 operator formulas F, K, F1, K1 and the identity f' = eps Gt w' + eps (F1 + eps Gt K1)
import sympy as sp
e, ep = sp.symbols('eta epsilon', real=True)
G = sp.exp(-e**2/4); Gd = [sp.diff(G, e, j) for j in range(6)]
u = sp.exp(-e**2/5)*(1 + e**2/7)                           # generic even decaying u; phi = u''' (odd, flux-free: int eta phi = 0)
phi = sp.diff(u, e, 3); f1 = sp.diff(u, e, 2); f2 = sp.diff(u, e, 1)      # d^{-1}phi, int_0^eta d^{-1}phi (u'(0) = 0)
L = lambda y: sp.diff(y, e, 2) + e/2*sp.diff(y, e) + y
psi = L(phi); P1 = sp.diff(phi, e) + e/2*phi + f1/2; P2 = phi + e/2*f1     # d^{-1}psi, int_0^eta d^{-1}psi
assert sp.simplify(sp.diff(P1, e) - psi) == 0 and sp.simplify(sp.diff(P2, e) - P1) == 0
T = lambda y, y2: Gd[0]*y - Gd[2]*y2
Z = lambda y, y1, y2: T(y, y2)/2 - (Gd[0]*y + Gd[1]*y1)
Tphi = T(phi, f2)
fp = sp.diff(phi, e)
F = Gd[0]*psi - Gd[2]*P2 + 2*Gd[1]*fp - 2*Gd[3]*f1 - Gd[0]*phi - Gd[1]*f1
K = Gd[0]*psi - Gd[2]*P2 - Gd[0]*phi/2 + Gd[2]*f2/2 + 2*Gd[1]*fp - 2*Gd[3]*f1
F1 = 3*Gd[1]*psi - Gd[2]*P1 - Gd[3]*P2 + (2*Gd[2] - e*Gd[1] - Gd[0])*fp - (4*Gd[1] + 2*Gd[3])*phi - (2*Gd[4] + Gd[2])*f1
K1 = 3*Gd[1]*psi - Gd[2]*P1 - Gd[3]*P2 + (2*Gd[2] - e*Gd[1] - Gd[0]/2)*fp - (sp.Rational(5, 2)*Gd[1] + 2*Gd[3])*phi - (2*Gd[4] - Gd[2]/2)*f1 + Gd[3]*f2/2
w = psi - ep*K; f = ep*F; Gt = Gd[0]/(1 - ep*Gd[0])
chk = {'K = L T~ phi': K - L(Tphi), 'F = L T~ phi + Z phi': F - (L(Tphi) + Z(phi, f1, f2)),
       "K1 = (K)' - G psi'": K1 - (sp.diff(K, e) - Gd[0]*sp.diff(psi, e)), "F1 = (F)' - G psi'": F1 - (sp.diff(F, e) - Gd[0]*sp.diff(psi, e)),
       "f' = eps Gt w' + eps(F1 + eps Gt K1)": sp.diff(f, e) - (ep*Gt*sp.diff(w, e) + ep*(F1 + ep*Gt*K1))}
for k, v in chk.items():
    vals = [abs(sp.N(v.subs({e: sp.Rational(t, 10), ep: sp.Rational(3, 23)}), 50)) for t in (3, 11, 27, -19, 46)]
    print('%-40s max |residual| at 5 points = %.2e' % (k, max(vals))); assert max(vals) < 1e-40
print('ALL EXACT')

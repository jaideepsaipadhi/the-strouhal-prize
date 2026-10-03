# 356: Theorem A's k=0 eps-deficit coupling as an operator on L^2_w(odd), hybrid weight; energy/log-norm bound.
# float (numpy, float64), grid-convergence checked => IND. Run: python3 thma356.py  (from scripts/)
import numpy as np, sys
nu = 2/65
def build(n, E, eps, s):
    eta = np.linspace(-E, E, n); h = eta[1]-eta[0]
    w = np.where(np.abs(eta) <= 6, np.exp(eta**2/4), np.exp(9.0)*(np.abs(eta)/6)**6.92)
    I = np.eye(n)
    D1 = (np.diag(np.ones(n-1), 1) - np.diag(np.ones(n-1), -1))/(2*h)
    D2 = (np.diag(np.ones(n-1), 1) + np.diag(np.ones(n-1), -1) - 2*I)/h**2
    L = D2 + np.diag(eta/2) @ D1 + I
    L[0, :] = 0; L[-1, :] = 0                                   # Dirichlet truncation at +-E
    # F: f = int_eta^E phi ; J: int_0^eta  (trapezoid)
    Cum = np.tril(np.ones((n, n)), 0)*h - 0.5*h*(I + np.tril(np.ones((n, n)), 0)*0); Cum = np.tril(np.ones((n,n)))*h
    Cum -= 0.5*h*np.eye(n); Cum[:, 0] -= 0.5*h; Cum[0, 0] = 0      # int_{-E}^{eta}
    F = Cum[-1:, :].repeat(n, 0) - Cum                           # int_eta^E
    i0 = n//2; J = Cum - Cum[i0:i0+1, :].repeat(n, 0)            # int_0^eta
    G = np.exp(-eta**2/4); pD = eta*G/2; pDp = (G - eta**2*G/2)/2  # phi_D/epsc and its eta-derivative
    c1 = -pD - eta*pDp/2
    K = np.diag(pDp) @ J @ F                                     # v-term time-derivative part
    N = np.diag(G) - np.diag(c1) @ F + np.diag(pDp*eta/2) @ F    # bounded part (sign s applied below)
    A = I + s*eps*(np.diag(G) + K)
    Gen = np.linalg.solve(A, L + s*eps*N)
    R = s*(N - 0.25*np.diag(G) - K @ Gen)                       # energy-form coupling (eps units)
    Sop = I - s*eps*K @ np.linalg.inv(A)                         # source multiplier
    # odd subspace basis
    m = n//2; P = np.zeros((n, m))
    for j in range(m): P[i0+1+j, j] = 1; P[i0-1-j, j] = -1
    Wd = np.diag(w*h)
    Mw = P.T @ Wd @ P; Ch = np.linalg.cholesky(Mw); Ci = np.linalg.inv(Ch)
    # quadratic form of L by exact integration by parts (hybrid weight): -int phi'^2 w + int phi^2 q w + kink term
    p = 6.92; a = np.abs(eta)
    q = np.where(a < 6, 1.0, 1 - 0.5*(p/2 + 0.5 + (p - p**2)/np.maximum(a, 6)**2))
    em = 0.5*(eta[1:] + eta[:-1]); am = np.abs(em)
    wm = np.where(am <= 6, np.exp(em**2/4), np.exp(9.0)*(am/6)**6.92)
    Dm = (np.eye(n, k=1) - np.eye(n))[:-1]/h
    QL = -(Dm.T @ np.diag(wm*h) @ Dm) + np.diag(q*w*h)
    k6 = np.argmin(np.abs(np.abs(eta) - 6)); g6 = np.exp(9.0)*(3 - p/6)
    for kk in (k6, n-1-k6): QL[kk, kk] -= 0.5*g6           # -1/2 phi(6)^2 g(6+) on each side
    def lognorm(Op, withL=False):
        B = P.T @ Wd @ Op @ P; S_ = 0.5*(B + B.T)
        if withL: S_ = S_ + P.T @ QL @ P
        return np.max(np.linalg.eigvalsh(Ci @ S_ @ Ci.T))
    def opnorm(Op):   # ||Op||_{L2w odd -> L2w}, Op maps odd->odd up to discretisation
        B = Ch.T @ np.linalg.solve(Mw, P.T @ Wd @ Op @ P) @ Ci.T
        return np.linalg.norm(B, 2)
    return dict(muL=lognorm(0*L, True), lam=lognorm(eps*R, True), muR=lognorm(R), normR=opnorm(R),
                normN=opnorm(N), normK=opnorm(K), cS=opnorm(Sop - I)/max(eps, 1e-30))
D_hi = 1.47; R0 = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0
eps0 = D_hi/(2*np.sqrt(np.pi*nu*R0))
print('== 356 Theorem-A k=0 coupling, R0 %.0f, D %.2f, eps0 = %.5f (IND float) ==' % (R0, D_hi, eps0))
for (n, E) in [(241, 12.0), (401, 14.0), (561, 16.0)]:
    for s in (+1, -1):
        r = build(n, E, eps0, s)
        print('n %d E %.0f s %+d | mu_L %.4g | Lambda(eps0) %.4g | mu_R %.4g ||R|| %.4g ||N|| %.4g ||K|| %.4g c_S %.4g'
              % (n, E, s, r['muL'], r['lam'], r['muR'], r['normR'], r['normN'], r['normK'], r['cS']))
# integrated growth with eps(tau)=eps0 e^{-tau/2}: int Lambda^+/(1-eps) dtau = int_0^eps0 Lambda^+(e) 2/(e(1-e)) de
n, E = 401, 14.0
out = {}
for s in (+1, -1):
    es = np.linspace(eps0/12, eps0, 12); rr = [build(n, E, e, s) for e in es]
    lam = np.array([r['lam'] for r in rr]); lamR = np.array([r['muR'] for r in rr])
    # monotone-cell upper sum
    de = es[1]-es[0]; integ = sum(max(lam[i], lam[min(i+1, 11)], 0)*2/(es[i]*(1-es[i+1] if i < 11 else 1-es[i]))*de for i in range(12))
    integ += max(lam[0], 0)*2/es[0]*es[0]   # crude for (0, eps0/40]: Lambda^+ <= Lambda^+(first cell) (checked monotone)
    crude = 2*eps0*max(lamR.max(), 0)/(1-eps0)
    print('  eps grid Lambda:', ' '.join('%.3g' % v for v in lam))  # no L dissipation used
    cS = build(n, E, eps0, s)['cS']
    G_int = (1+eps0*cS)/np.sqrt(1-eps0)*np.exp(integ); G_cr = (1+eps0*cS)/np.sqrt(1-eps0)*np.exp(crude)
    out[s] = (G_int, G_cr)
    print('s %+d: max Lambda %.4g, int Lambda+ = %.4g  => G_LN = %.4f ; crude (drop L): 2eps0 mu_R/(1-eps0) = %.4g => G = %.4f'
          % (s, lam.max(), integ, G_int, crude, G_cr))
Gw = max(max(v) for v in out.values()); Gb = max(v[0] for v in out.values())
for lab, Gv in [('G_LN (L-dissipation used)', Gb), ('G crude (worst)', Gw)]:
    te = 0.188*Gv/1.00567; z1 = 0.0851 + (0.1147-0.0851)/(1-0.188)*(te-0.188)
    print('%s = %.4f : tau_eff(P=1) %.3f  Z1(K1n480) ~ %.4f  ; room P*G<=7.44 -> P_max %.2f' % (lab, Gv, te, z1, 7.44/Gv))

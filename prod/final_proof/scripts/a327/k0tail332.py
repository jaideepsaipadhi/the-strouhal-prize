# 332: k0 Gaussian-tail lemma (Lemma K0) for the time-mean deficit, |eta| > eta_c, x >= R0.
# Exact reduction: f_tau = L0 f + S, L0 = d^2 + (eta/2) d + 1/2.  With f = G g, G = e^{-eta^2/4}:
#   g_tau = g'' - (eta/2) g' + S/G   (pure OU generator, no zeroth-order term)  [checked symbolically below].
# Maximum principle (OU, bounded g, Phragmen-Lindelof class |g| <= C e^{eta^2/4 - eps}):
#   |f(tau,eta)| <= A G(eta) [ M0 + Phi ],  M0 = sup_eta |f(0,eta)|/(A G(eta))   (DATA hypothesis D),
#   Phi = int_0^inf sup_eta |S/G| dtau / A                                   (FORCING hypothesis S).
# So (TL) holds with lam = 1/4 (p = 0) and K = M0 + Phi.  Forcing model (hyp S): |S| <= s0 A1(x)^2 e^{-eta^2/2} poly-free,
#   A1(x) = A1(R0) e^{-gam1 (x-R0)}, dtau = dx/x  =>  Phi <= s0 A1^2 /(2 gam1 R0 A)  (since 1/x <= 1/R0).
import os, sys
from flint import arb
A1, GAM1, R0 = 0.2228, 3.96e-3, 300.0
def check_reduction():
    import sympy as sp
    t, e = sp.symbols('tau eta'); g = sp.Function('g')(t, e); G = sp.exp(-e**2/4); f = G*g
    L0 = sp.diff(f, e, 2) + e/2*sp.diff(f, e) + f/2
    return sp.simplify(L0/G - (sp.diff(g, e, 2) - e/2*sp.diff(g, e))) == 0
def K_lemma(M0, s0, A):
    Phi = arb(repr(s0))*arb(repr(A1))**2/(2*arb(repr(GAM1))*arb(repr(R0))*arb(repr(A)))
    return arb(repr(M0)) + Phi, Phi
def share(etac, K, lam=0.25):
    c = 2*arb(repr(lam)) - arb(1)/8
    v = K**2*(arb.pi()/c).sqrt()*(arb(repr(etac))*c.sqrt()).erfc()
    return (v/(arb.pi()/(arb(3)/8)).sqrt()).sqrt()
def Kmax(etac, target=0.02):
    return arb(repr(target))/share(etac, arb(1))
if __name__ == '__main__':
    print('reduction L0(G g)/G = OU g :', check_reduction())
    A = float(os.environ.get('K0_A', 2.28)); M0 = float(os.environ.get('K0_M0', 1.0)); s0 = float(os.environ.get('K0_S0', 1.0))
    K, Phi = K_lemma(M0, s0, A)
    print('K = M0 + Phi = %s (M0 %g, Phi %s; s0 %g, A %g)' % (K.str(5), M0, Phi.str(5), s0, A))
    for ec in (5, 6, 7):
        print('eta_c %g: share(K=1) %s  K_max(0.02) %s  share(K) %s' % (ec, share(ec, arb(1)).str(4), Kmax(ec).str(4), share(ec, K).str(4)))

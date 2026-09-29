import pickle, sympy as sp, numpy as np, mpmath as mp
ex = pickle.load(open('kern_exact.pkl', 'rb'))
r, sig, Ez, K0, K1 = sp.symbols('r sigma Ez K0 K1', positive=True); sn = sp.Symbol('sn', real=True)
f = sp.lambdify((r, sig, sn, Ez, K0, K1), ex, 'mpmath')
mp.mp.dps = 50; a = mp.mpf(65)/4
def val(R, T):
    R = mp.mpf(R); s = mp.sin(T/2); z1 = R*mp.cos(T)
    v = f(R, s, mp.sin(T), mp.e**(a*z1), mp.besselk(0, a*R), mp.besselk(1, a*R))
    return float(2*R/65*mp.sqrt(sum(x**2*w for x, w in zip(v, (1, 2, 1, 1, 2, 1)))))
best = (0, None)
for R in [10**e for e in np.linspace(-8, 0, 33)]:
    m = max((val(R, T), T) for T in np.linspace(0, np.pi, 91)); best = max(best, (m[0], R, m[1]))
    if R in (1e-8, 1e-6, 1e-4, 1e-2, 1.0) or abs(np.log10(R) % 1) < 1e-9: print("r=%.0e  max_theta nu r|gradE| = %.5f (theta=%.2f)" % (R, m[0], m[1]))
print("overall", best)

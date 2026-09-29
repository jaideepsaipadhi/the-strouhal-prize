# 30_WALL_WIENER §2-§5: wall-drift loop constants in the Wiener layer class.  FLOAT (INDICATIVE) except where noted.
#   (1) sanity checks of the PROVED lemmas W2/W3 against scipy complex Bessel K (|E|<=1, |1-E|<=Q, |D'|<=Dp);
#   (2) the loop kernels c^theta, c^r, c^{C2} (normalised: contribution to q is c/(|k'| Omega) per unit datum);
#   (3) q(K) and k_w for ||tau||_A in {2,5,10,20} at Omega = 0.42.
# Usage: python3 wall_wiener_q.py [Omega]     (~20-40 s)
import sys, math
import numpy as np
from scipy.special import kve
nu = 2.0/65.0
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
SQ = math.sqrt(2.0)/3.0            # decay constant of |K_n(k0 r)/K_n(k0)| (21 §3.4)
E1 = 3.0/(math.sqrt(2.0)*math.e)   # sup_y y e^{-b'y} = E1/s'
def s_of(k): return math.sqrt(abs(k)*OM/nu)

# ---------- majorants (formulas PROVED in 30 §2) ----------
def rho_low(n, s, t):              # lower bound for |R_n(k0 t)|, k0 = s e^{i pi/4}
    n = abs(n)
    if n == 0: return (s*t)**2/(s*t + 4.0)
    return (n - 1) + SQ*s*t
def Qn(n, s, y):                   # s^2 int_1^{1+y} t/rho_n(t) dt  (closed form)
    n = abs(n)
    if n == 0: return s*y + 4.0*np.log1p(y)
    a, b = n - 1.0, SQ*s
    if a == 0: return s*s*y/b
    return s*s*(y/b - (a/b**2)*np.log((a + b*(1+y))/(a + b)))
def Dm(n, s, y):  return (1+y)**(-abs(n))*np.minimum(2.0, Qn(n, s, y))
def Dpm(n, s, y):
    g = np.minimum(np.exp(-SQ*s*y), (1+y)**(-abs(n)))
    return abs(n)/(1+y)*Dm(n, s, y) + g*s*s*(1+y)/rho_low(n, s, 1+y)

# ---------- (1) lemma sanity checks with exact Bessel ----------
def exact(n, s, y):
    z = s*np.exp(1j*np.pi/4); r = 1 + y
    g = kve(n, z*r)/kve(n, z)*np.exp(-(z*r - z))
    E = r**n*g
    R = lambda w: w*kve(n, w)/kve(n-1 if n > 0 else 1, w)
    return g, E, R(z)
worst = {"|E|": 0.0, "|1-E|/Q": 0.0, "|D|/Dm": 0.0, "|R|/(s+2n+2)": 0.0, "|D'|/Dpm": 0.0}
for s in [3.9, 6.0, 19.0, 60.0, 200.0]:
    y = np.concatenate([np.linspace(1e-6, 3.0/s, 200), np.linspace(3.0/s, 2.0, 400)])
    for n in [0, 1, 2, 3, 5, 8, 13, 30, 80, 200, 500]:
        try:
            g, E, R = exact(n, s, y)
        except Exception:
            continue
        if not np.all(np.isfinite(E)): continue
        D = (1+y)**(-n)*(1 - E)
        h = 1e-6; g2, E2, _ = exact(n, s, y + h); Dp = ((1+y+h)**(-n)*(1 - E2) - D)/h
        worst["|E|"] = max(worst["|E|"], np.max(np.abs(E)))
        worst["|1-E|/Q"] = max(worst["|1-E|/Q"], np.max(np.abs(1-E)/Qn(n, s, y)))
        worst["|D|/Dm"] = max(worst["|D|/Dm"], np.max(np.abs(D)/Dm(n, s, y)))
        worst["|D'|/Dpm"] = max(worst["|D'|/Dpm"], np.max(np.abs(Dp)/Dpm(n, s, y)))
        worst["|R|/(s+2n+2)"] = max(worst["|R|/(s+2n+2)"], abs(R)/(s + 2*n + 2))
print("lemma checks (all must be <= 1):", {k: round(float(v), 4) for k, v in worst.items()})

# ---------- (2) loop kernels ----------
yy = np.concatenate([np.geomspace(1e-7, 1e-2, 1500), np.linspace(1e-2, 3.0, 6000)[1:]])
wq = np.gradient(yy)    # crude trapezoid weights (INDICATIVE)
def ker(s, sp, nmax=None):
    """sup over output mode n of the normalised kernels (per unit |tau_m||a'_n'|):
       cth  : theta-part  (trace 2.4521 + D-part),   multiplies ||tau||_A
       cr   : r-part per |m| (trace 3.828/s' + D-part), multiplies ||d_theta tau||_A
       c2th, c2r : the same with the O(y^2) remainder, multiply C2^A and C2,1^A."""
    bp = SQ*sp; e = np.exp(-bp*yy)
    nmax = nmax or int(6*max(s, sp)) + 60
    best = [0.0, 0.0, 0.0, 0.0]
    for n in range(0, nmax + 1):
        Rn = s + 2*n + 2
        if n == 0:
            cth = 2*(1 + 2/s)*E1; cr = 2*(1 + 2/s)*1.2185/sp
            c2th = 2*(1 + 2/s)*1.2185/sp; c2r = 2*(1 + 2/s)*2.139/sp**2
        else:
            D, Dp = Dm(n, s, yy), Dpm(n, s, yy)
            f = sp*Rn/s
            cth = math.pi*E1 + f*n*np.sum(wq*yy*e*D)
            cr = math.pi*1.2185/sp + f*np.sum(wq*(1+yy)*yy**2/2*e*Dp)
            c2th = math.pi*1.2185/sp + f*n*np.sum(wq*yy**2/2*e*D)
            c2r = math.pi*2.139/sp**2 + f*np.sum(wq*(1+yy)*yy**3/6*e*Dp)
        for i, v in enumerate([cth, cr, c2th, c2r]): best[i] = max(best[i], v)
    return best

print("\nkernels c(s,s') [q-contribution = c * datum / (|k'| Omega)]; Omega = %.3f" % OM)
print("  k    k'  |  c_theta   c_r(*s')  c2_theta(*s')  c2_r(*s'^2)")
tab = {}
for k in [26, 60, 100, 287, 1000, 3000]:
    for kp in [26, 100, 287, 1000]:
        s, sp = s_of(k), s_of(kp)
        c = ker(s, sp)
        tab[(k, kp)] = c
        print("%5d %5d | %8.3f  %8.3f  %8.3f  %8.3f" % (k, kp, c[0], c[1]*sp, c[2]*sp, c[3]*sp*sp))

# ---------- (3) thresholds ----------
# q(K) = sup_{k,k' >= K} [c_th ||tau|| + c_r ||dtau|| + c2 terms] / (|k'| Omega);  sup over k at fixed k' from the grid,
# k' = K is binding (checked on the grid: c / k' decreasing in k').
print("\nthresholds (theta-part only, ||dtau||_A and C2 terms reported separately):")
for K in [26, 60, 100, 287]:
    sK = s_of(K)
    cmax = max(ker(s_of(k), sK)[0] for k in [K, 2*K, 5*K, 20*K, 100*K])
    print("  K=%4d: sup_k c_theta(k,K) = %.3f  ->  q_theta(K) = %.4f * ||tau||_A" % (K, cmax, cmax/(K*OM)))
cth_star = max(tab[(k, 26)][0] for k in [26, 60, 100, 287, 1000, 3000])
print("\nk_w (q <= 1/2 and q <= 1) from the theta part, c* = %.3f (sup over the grid), plus the r-part estimate:" % cth_star)
for T in [2, 5, 10, 20]:
    for qt in [0.5, 1.0]:
        kw = math.ceil(cth_star*T/(qt*OM))
        # consistency: recompute c at k'=kw (c decreases slowly with s')
        c_kw = max(ker(s_of(k), s_of(kw))[0] for k in [kw, 5*kw, 50*kw])
        kw2 = math.ceil(c_kw*T/(qt*OM))
        print("  ||tau||_A=%2d  q<=%.1f : k_w = %5d (c at k_w: %.3f -> k_w = %d)" % (T, qt, kw, c_kw, kw2))

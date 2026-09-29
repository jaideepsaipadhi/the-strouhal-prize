# 104 (C_TA v2): weighted time-tail slot t, exterior SPLIT low range l1(1+|k|), |k| < K_E.
# C_TA(w) = (sum_{|k|<K_E} ((1+|k|)/w_k * cta(k))^2)^{1/2}   (L101-1 with tail weight w)
# Tail-inverse commutator (REFEREE 101): q(w) = g_T * sum_{j!=0} (rho_j - 1)(sup|U_j|/Lam + sup|grad U_j|/Lam^2),
#   rho_j = sup_k w_k / w_{k-j};  g_T,w = g_T/(1-q)  (Neumann).  Figure of merit Phi = C_TA(w)/(1-q) (A_t is prop. to g_T).
# Plug-ins (referee): C' = sum|j| sup|U_j| = 0.25, G' = sum|j| sup|grad U_j| = 1.0; g_T = 86; Lam = 6.025.
# Two j-profiles: (J1) all oscillation at |j| = 1 (shedding-dominated); (J50) worst case over |j| <= 50 given C', G'.
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'kn0_rows.json')))
Lam, KE = R['Lam'], R['KE']; nu = 2/65; vbar, G_A = 0.25, 0.15; SQ = math.sqrt(2) + 1
Lh = json.load(open(os.path.join(HERE, 'kn0_kernel.json')))['Lh']
LR = np.array([R['per_k'][str(k)]['LR'] for k in range(KE)]); LC = np.array([R['per_k'][str(k)]['LC'] for k in range(KE)])
gT, Cp, Gp = 86.0, 0.25, 1.0
kappa = gT*(Cp/Lam + Gp/Lam**2)            # = 5.93: q for w = 1+|k| (M = 1)
comm = 1/Lam**2 + 2*nu/Lam + nu/(98*Lam**2)
def cta(LR, LC, vc):                        # vc = 2 (99/kn0) or 1 (87-F)
    return Lh/Lam**2 + LR*(comm + vc*vbar/Lam + G_A/Lam**2) + nu*LC*SQ/Lam
# 79 float kernel (IND), step-interpolated at k' <= k (conservative only if monotone)
t79 = {0: (292.5, 188.6), 1: (239.6, 159.1), 2: (219.0, 134.1), 4: (167.1, 97.3), 8: (110.8, 50.3), 16: (72.6, 12.4),
       32: (48.7, 2.96), 64: (34.5, 1.49), 128: (25.1, 0.75), 256: (18.2, 0.37)}
ks79 = sorted(t79)
LR79 = np.array([t79[max(x for x in ks79 if x <= k)][0] for k in range(KE)])
LC79 = np.array([t79[max(x for x in ks79 if x <= k)][1] for k in range(KE)])
S = {'A 99-rigorous, 2vbar (=101)': cta(LR, LC, 2), 'B 99-rigorous, vbar (87-F)': cta(LR, LC, 1),
     'C 79-float kernel, vbar': cta(LR79, LC79, 1), 'D floor Lh/Lam^2 only': np.full(KE, Lh/Lam**2)}
k = np.arange(KE); mult = np.where(k == 0, 1, 2)         # |k| < K_E, both signs
def CTA(c, w): return math.sqrt(np.sum(mult*((1 + k)/w*c)**2))
def q_lin(M): return kappa/M                               # rho_j - 1 <= |j|/M, sharp at k-j = 0
def q_exp(d, J): return kappa*(math.expm1(J*d)/J)          # rho_j - 1 <= e^{d|j|}-1 <= |j| (e^{dJ}-1)/J for |j|<=J
out = {}
print(f"kappa = g_T(C'/Lam + G'/Lam^2) = {kappa:.3f};  Lh/Lam^2 = {Lh/Lam**2:.3f}")
for name, c in S.items():
    print(f"\n== {name}:  cta(0,1,2,4,16,64,289) = " + ", ".join(f"{c[i]:.2f}" for i in (0, 1, 2, 4, 16, 64, 289)))
    print(f"   w=1+|k| (M=1, FALSE per referee): {CTA(c, 1 + k):.0f};  w=1: {CTA(c, np.ones(KE)):.0f}")
    row = {}
    for M in (6.5, 8, 10, 15, 25, 40, 50, 100):
        q = q_lin(M); v = CTA(c, 1 + k/M)
        row[f'lin{M}'] = (v, q, v/(1 - q))
        print(f"   lin M={M:5}: C_TA={v:8.0f}  q={q:.3f}  Phi=C_TA/(1-q)={v/(1-q):8.0f}")
    for J in (1, 50):
        best = None
        for d in np.linspace(0.002, 0.16, 400):
            q = q_exp(d, J)
            if q >= 0.97: continue
            w = np.minimum(np.exp(d*k), 1 + k)             # submultiplicative, rho_j <= e^{d|j|} (104 L2)
            v = CTA(c, w); ph = v/(1 - q)
            if best is None or ph < best[0]: best = (ph, d, v, q)
        row[f'expJ{J}'] = best
        print(f"   exp min(e^(d|k|),1+|k|), J={J:2d}: best Phi={best[0]:8.0f} at d={best[1]:.4f} (C_TA={best[2]:.0f}, q={best[3]:.3f})")
    out[name] = row
json.dump(out, open(os.path.join(HERE, 'cta2_scan.json'), 'w'), indent=1, default=float)

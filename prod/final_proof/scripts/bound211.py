"""bound211.py -- doc 211: Lemma 211 assembly on the band bottom K in [120, 160].
  y <= yS(K) + sqrt( (T/K)^2 (a0^2 + a1^2) + a2^2 ),   x <= xS(K) + same with exterior constants,
  a0 = min(2 N1U, N1U + N0g)[m=0F] + (th/K) 2 L1 N1[0F]                 (group m = 0, free flux; IBP or direct form)
  a1 = min(2 sup N1U', sup N1U' + sup N0g)[1<=m<=400] + (th/K)(L1 N1 + L1p N0)[m=1],   N1U' = min(N1U, Uinf N1)
  a2 = (Uinf Y/sqrt K + gf T/K) * N0tail(K, 401)                        (rigorous m-tail, tail211.py)
  T, Y from g3_209.bound(K) (Step 1_w, certified constants, Omega_lo = 0.4355); th = theta_{1/4}(K).
Frozen inputs: mid211.py (OUT=N, Omega = 0.4355, hx = 1e-3), hard-coded below from the logs.  FLOAT (IND) except as noted in 211."""
import sys, io, contextlib, numpy as np
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts')
sys.argv = ['g3_209.py', '0.4355', '1', 'core']
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('/root/cyl/prod/final_proof/scripts/g3_209.py').read().split('for K in [64')[0])
from tail211 import N0tail
Uinf, gf, L1, L1p, J = 1.3895, 8.2634, 1.7767, 3.194, 16
# core: K -> (yS_0F, N0g_0F, N1U_0F, N1_0F, N1U_1, N1_1, N0_1, N0g_1)
core = {120: (0.26019, 5.8409, 2.9385, 10.686, 0.67307, 0.33891, 1.2246, 0.46808),
        130: (0.25508, 5.8571, 2.9212, 10.906, 0.67399, 0.33977, 1.2246, 0.46814),
        140: (0.25044, 5.8716, 2.9053, 11.113, 0.67472, 0.34064, 1.2246, 0.46820),
        150: (0.24619, 5.8848, 2.8906, 11.309, 0.67532, 0.34151, 1.2246, 0.46825),
        160: (0.24228, 5.8967, 2.8769, 11.496, 0.67581, 0.34239, 1.2246, 0.46830)}
# ext (L_w weights): K -> (xS, N0g_0F, N1U_0F, N1_0F, N1U_1, N1_1, N0_1, N0g_1)
ext = {120: (0.0, 0.0, 13.750, 13.750, 1.4655, 1.4646, 1.7767, 2.4006),
       130: (0.0, 0.0, 14.032, 14.032, 1.4662, 1.4651, 1.7767, 2.4006),
       140: (0.0, 0.0, 14.298, 14.298, 1.4668, 1.4657, 1.7767, 2.4006),
       150: (0.0, 0.0, 14.549, 14.549, 1.4675, 1.4663, 1.7767, 2.4007),
       160: (0.0, 0.0, 14.789, 14.789, 1.4681, 1.4668, 1.7767, 2.4007)}
def half(K, d, a, b):
    s0, n0g, n1u, n1, n1u1, n11, n01, n0g1 = d
    th = 0.25*(1 + J/K)**1.25
    a0 = min(2*n1u, n1u + n0g) + th/K*max(2*L1*n1, L1*n1 + L1p*3.8551)
    u1 = min(n1u1, Uinf*n11)
    a1 = min(2*u1, u1 + n0g1) + th/K*max(2*L1*n11, L1*n11 + L1p*n01)
    r = bound(K); T, Y = r['T'], r['Y']
    a2 = (Uinf*Y/np.sqrt(K) + gf*T/K)*float(N0tail(a, b, 401, K).upper().str(8, radius=False))
    return s0 + np.sqrt((T/K)**2*(a0**2 + a1**2) + a2**2), (T/K, a0, a1, a2)
print(" K    T/K     a0(y)  a1(y)  a2(y)   y<=     a0(x)  a1(x)  a2(x)   x<=     x*y")
for K in sorted(core):
    y, (t, a0, a1, a2) = half(K, core[K], 37, 50)
    x, (_, b0, b1, b2) = half(K, ext[K], 20, 24)
    print(f"{K:4d} {t:.5f} {a0:6.3f} {a1:6.3f} {a2:6.3f} {y:7.4f} {b0:6.3f} {b1:6.3f} {b2:6.3f} {x:7.4f} {x*y:7.4f}")

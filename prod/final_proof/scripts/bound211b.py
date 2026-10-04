"""bound211b.py -- doc 211: x.y on the band bottom K in [120, 160] with Lemma 211 (localised remainder), 0F gauge, G3 ||u|| <= T/K.
  y(K) <= sup_{k>=K} y_S^{0F}(k) + (T/K)(sup_{k>=K,m} NU_c + sup_{k>=K,m} Ng_c)
  x(K) <= x_S + (T/K)(sup NU_e + sup Ng_e)
Monotone-cell covering: on [K_i, K_{i+1}] use y_S(K_i), T(K_i)/K_i (both decreasing in K), NU at k = 120 (decreasing in k),
Ng at k -> infinity (increasing in k).  Inputs: frozen210.py 0F at Omega_lo (k' = k*0.4355/0.43654), midk211.py.  FLOAT (IND).
usage: python3 bound211b.py"""
import numpy as np
nu = 2/65; Om = 0.4355; J = 16
Uinf, gf, gsym, L1, L1p = 1.3895, 8.2634, 4.1304, 1.7767, 3.194          # 209 (pol_k16)
def TK(K):   # 209 Step 1_w (g3_209.bound, T part), per unit B: returns T/K >= ||u||
    th = lambda s: s*(1 + J/K)**(s + 1); Omp = Om - gf/K
    aa = Uinf/np.sqrt(K); c1 = th(0.5)*L1/K**1.5; c2 = (gsym + th(0.5)*L1p/K)/K
    f = lambda Y: nu*Y*Y - (lambda T: T + c1*T*Y + c2*T*T)((1 + aa*Y)/Omp)
    lo, hi = 0.0, 1.0
    while f(hi) < 0: hi *= 2
    for _ in range(200):
        mid = (lo+hi)/2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return (1 + aa*hi)/Omp/K
Kg = np.arange(120, 161, 5)
yS = np.array([2.5300e-01, 2.5046e-01, 2.4803e-01, 2.4573e-01, 2.4352e-01, 2.4141e-01, 2.3939e-01, 2.3745e-01, 2.3559e-01])
NUc, Ngc = 2.885, 6.11        # core 0F: NU(120) = 2.8845 (decreasing in k); Ng(k->inf) = 6.0995 (+0.2 % hx margin)
NUe, Nge = 3.845, 7.94        # ext  0F: 3.8441; 7.9224
xS = 3e-11
N1c0, N0c0, N1e0, N0e0 = 1.9538, 1.6184, 7.5447, 3.3329                  # 210 (0Z, unlocalised) for comparison
print(" K     T/K      y_S     y<=     x<=     x.y   | 210-form x.y (U_inf N1 + g_f N0, 0Z N's, 0F y_S)")
for i, K in enumerate(Kg):
    t = TK(K); y = yS[i] + t*(NUc + Ngc); x = xS + t*(NUe + Nge)
    y0 = yS[i] + t*(Uinf*N1c0 + gf*N0c0); x0 = t*(Uinf*N1e0 + gf*N0e0)
    print(f"{K:4d} {t:.5f} {yS[i]:.4f} {y:.4f} {x:.4f} {x*y:.4f}  | {x0*y0:.3f}")
t = TK(120)
for tgt in (2.0, 2.5):
    s = 1.0
    while (yS[0] + t*s*(NUc + Ngc))*(t*s*(NUe + Nge)) < tgt: s += 0.001
    print(f"K=120: x.y reaches {tgt} when all four remainder constants are scaled by {s:.3f}")

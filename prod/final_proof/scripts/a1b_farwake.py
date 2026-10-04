# 79 §1.4: the k = 0 far wake of Lambda_R (REFEREE 66-67: "still growing at R = 1e5").  FLOAT, INDICATIVE.
# W(x) ||E_0(x - .)||_{L2(collar)} along the wake (theta in [0, 3 sqrt(1/(a R))]) for R up to 1e9, with the
# closed-form asymptote.  Leading wake term of the k = 0 Oseen tensor (08 §2): |E|_F ~ (a/pi) e^{-a s} K0-type,
# |E|^2 ~ (a/(2 pi r)) e^{-2 a s} (the e1 e1 entry dominates).  With s(x - y) ~ (x2 - y2)^2/(2R):
#   R << 2a*100^2: the collar meets the wake in two patches (y1 = +-~99): W^2 int ~ 2*2*sqrt(pi R/(2a)) * a/(2 pi R) * R
#                  ~ (2/pi) sqrt(2 pi a) R^{1/2}/... -> grows like R^{1/4} in Lambda
#   R >> 2a*100^2: the whole collar is inside the wake: W^2 int -> a |C|/(2 pi) = a*pi*(100^2 - 98^2)/(2 pi)
#   so Lambda -> sqrt(a (100^2 - 98^2)/2) = 56.8 from below (66's "57").
# Usage: python3 a1b_farwake.py   (~2 min)
import time, numpy as np
import a1_weak as A
a = A.a
t0 = time.time()
lim = np.sqrt(a*(100**2 - 98**2)/2)
print(f"asymptote sqrt(a(100^2-98^2)/2) = {lim:.3f}")
for R in (1e4, 1e5, 3e5, 1e6, 3e6, 1e7, 1e8, 1e9):
    ths = np.linspace(0, 3*np.sqrt(1/(a*R)) + 150/R, 9)
    best = 0
    for t in ths:
        x1, x2 = R*np.cos(t), R*np.sin(t)
        v = A.W(x1, x2)*np.sqrt(A.polar_int(x1, x2, A.Efro, 2.0, 600, 1600)); best = max(best, v)
    print(f"R={R:9.1e}  sup_theta W||E_0||_L2(collar) = {best:8.3f}   ({time.time()-t0:.0f}s)", flush=True)
print("done")

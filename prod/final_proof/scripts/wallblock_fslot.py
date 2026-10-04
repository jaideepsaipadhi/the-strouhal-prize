# 39 §6.3: pointwise (f) slot, d-half and b rows of the wall layer, pure Parseval (sup datum S_f = sup W^2|f| only).
#   a_n = int A^f_n(r) f_n(r) dr ,  A^f_n = A^th_n * r/(i n)   (the theta-flux kernel without the in/r factor)
# FLOAT (INDICATIVE); tails n > N by the PROVED majorants of 39 §3.2.   Usage: python3 wallblock_fslot.py [Omega]
import sys, math
import numpy as np
from wallblock_kernels import kernels, nu, _geo_sums
import wallblock_parseval as WP
from wallblock_hybrid import c_weights, c_major
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
pref = math.sqrt(6.0)/math.sqrt(nu*OM)
def s_of(k): return math.sqrt(abs(k)*OM/nu)
print("Omega = %.2f; f slot (S_f = sup W^2|f|), wall layer rows" % OM)
for k in [3, 26, 100, 287, 1000]:
    s = s_of(k); N_out = 800; N_in = max(N_out, int(math.ceil(0.62*s*s)) + 10)
    ri = WP.r_in if s < 150 else WP.r_in[::3]; wi = WP.trap_w(ri)
    c0, cv = c_weights(s, min(max(N_out, N_in), 4096))
    if max(N_out, N_in) > cv.size:
        cv = np.concatenate([cv, [c_major(s, n) for n in range(cv.size + 1, max(N_out, N_in) + 1)]])
    dsum = 0.0; bsum = 0.0
    for (r, w, N) in [(WP.r_out, WP.w_out, N_out), (ri, wi, N_in)]:
        KK = kernels(s, r, N)
        n = np.arange(1, N + 1)[:, None]
        Af = np.abs(KK['Ath_T'] + KK['Ath_D'])*r[None, :]/n
        m = N + 1
        if (r > 1).all():
            c1 = 2.0 + (s + 2.0)/m; c2 = m/(m - 1.0)
            a = c1*c2*(r*r - 1)/2/nu; b1 = 0.5/nu
            S0, S1, S2 = _geo_sums(r**-2.0, m)
            tl_d = r*r*(a + b1/m)**2*S0
            c3 = 2 + s*s/(m*(m - 1.0))
            tl_b = 6*c3*c3*r*r*(a*a*S2 + 2*a*b1*S1 + b1*b1*S0)
        else:
            S0, S1, S2 = _geo_sums(r**2.0, m)
            tl_d = r*r*S0/(4*nu*nu*m*m)
            c3 = 2 + s*s/(m*(m - 1.0))
            tl_b = 6*c3*c3*r*r*S0/(4*nu*nu)
        Phd = np.sqrt(2*(np.sum(Af**2, axis=0) + tl_d))
        Phb = np.sqrt(2*(np.sum((cv[:N, None]*Af)**2, axis=0) + tl_b))
        L = WP.L_flux(r)
        dsum += np.sum(Phd*L*w); bsum += np.sum(Phb*L*w)
    a0 = (s + 2)/(2*nu*s*s)
    print("  k = %5d (s = %6.2f):  d-half coef %7.0f   (30 §7.2 Hoelder-free route: see there)   b-row coef %8.0f" %
          (k, s, pref*nu*s*(dsum + a0), bsum + c0*a0))

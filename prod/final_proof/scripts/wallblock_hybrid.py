# 39 §4-§6: HYBRID split of the wall layer amplitudes a_n (n != 0):
#   |n| <  N_c = 2^j0 : explicit mode kernels, Parseval per circle, SUP datum only       -> coefficient c_S
#   |n| >= N_c        : dyadic-block Bernstein  sum_{n in B_j} |F_n(r)| <= beta_j h(r),
#                       beta_j = pi^a 2^{j/2} 2^{-(j+1)a},  B_j = {2^j <= |n| < 2^{j+1}}  (sum_{j>=0} beta_j = B_alpha)
#                       h(r) = tangential C^alpha seminorm of the polar components of F on the circle r  -> c_H (and some c_S)
# Rows: d-half (30 §1 normalisation) and b (weight W, 24: b = sup W|grad omega|; c_n = sup_r W |grad(g_n e^{in theta})|).
# Slots: flux G (S = sup W^2|G|, H = [W^2 G]_alpha) and Omega-class m (S_m = |k| sup W|m|, H_m = |k|[Wm]_alpha).
# FLOAT (INDICATIVE).  Usage: python3 wallblock_hybrid.py [Omega] [k1,k2,...]   (~1.5 min per k)
import sys, math, time
import numpy as np
from wallblock_kernels import kernels, tail_sq, nu, kap, K_ratios
from scipy.special import kve
import wallblock_parseval as WP
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
WP.OM = OM
pref = math.sqrt(6.0)/math.sqrt(nu*OM)
al = 0.75
def s_of(k): return math.sqrt(abs(k)*OM/nu)
def beta(j): return math.pi**al*2**(j/2)*2**(-(j + 1)*al)
Bal = sum(beta(j) for j in range(400))
r_out, r_in, w_out, w_in = WP.r_out, WP.r_in, WP.w_out, WP.w_in
J = 48

# ---- data profiles per circle -------------------------------------------------------------
def Lsup(slot, r):      # ||F(r,.)||_{L^2 theta} per unit S
    return WP.L_flux(r) if slot == 'G' else WP.L_m(r)
def hprof(slot, r):     # h_pol(r) <= hH(r) H + hS(r) S
    if slot == 'G':
        ra = np.where(r >= 1, r**al, r**(-al)); z = np.where(r < 1, np.clip(2*r - 1, 0, 1), 1.0)
        return z*ra/(1 + r), z*(3.42*ra + 1.34)/(1 + r)
    else:
        sq = np.sqrt(1 + r); z = np.clip((r - 0.8)/0.2, 0, 1)
        hH = np.where(r >= 1, r**al/sq, z*19.5/math.sqrt(2))
        hS = np.where(r >= 1, (1.71*(2*r)**(1 - al)*r**al/sq + 1.34)/sq, z*19.5/math.sqrt(2))
        return hH, hS

# ---- b-row weights c_n = sup_{r>=1} W_max(r) |grad(g_n e^{in th})| ------------------------
def c_weights(s, N):
    k = kap(s)
    rr = 1 + np.concatenate([[0.0], np.geomspace(1e-6, 80/s, 1500)])
    z = k*rr
    pz = K_ratios(z, N + 1); pk = K_ratios(np.array([k]), N + 1)[:, 0]
    lg0 = np.log(kve(0, z)/kve(0, k)) - (z - k)
    g0 = np.exp(lg0); g0p = g0*(-k*pz[0])
    lg = lg0[None, :] + np.cumsum(np.log(pz[0:N]) - np.log(pk[0:N])[:, None], axis=0)
    n = np.arange(1, N + 1)[:, None]
    g = np.exp(lg); gp = g*(n/rr[None, :] - k*pz[1:N+1])
    Wm = np.sqrt((1 + rr)*(2*rr + 1))
    c = (Wm[None, :]*np.sqrt(np.abs(gp)**2 + (n*np.abs(g)/rr[None, :])**2)).max(axis=1)
    c0 = (Wm*np.abs(g0p)).max()
    return c0, c
def c_major(s, n): return math.sqrt(6)*(2*n + s*s/(n - 1.0))

# ---- tail majorants of individual |A^r_n|, |A^th_n| for n > N (39 §3.2) -------------------
def tail_ab(s, r, N):
    m = N + 1; c1 = 2.0 + (s + 2.0)/m; c2 = m/(m - 1.0)
    a = c1*c2*(r*r - 1)/2/nu; b1 = 0.5/nu; b2 = (c1*c2*r*r + 0.5*(1 + c2*s*s*r*r/m**2))/nu
    return a, b1, b2
def blockmax_tail(s, r, lo, hi, N, wfun=None):
    """max over integer n in [lo,hi], n > N, of (|A^r_n| + |A^th_n|) * w(n)  (w = 1 or c_major) using majorants.
    Evaluated on a dense geometric n-grid inside the block (INDICATIVE for the max of a unimodal expression)."""
    lo = max(lo, N + 1)
    if lo > hi: return np.zeros_like(r)
    ns = np.unique(np.round(np.geomspace(lo, hi, 48)).astype(np.int64)).astype(float)[:, None]
    out = np.zeros((ns.shape[0], r.size))
    o = r > 1
    if o.any():
        a, b1, b2 = tail_ab(s, r[o], N)
        out[:, o] = r[o][None, :]**(-ns)*(2*a[None, :]*ns + b1 + b2[None, :])
    i = ~o
    if i.any():
        m = N + 1; d = math.exp(s*s/(4.0*(m + 1))) - 1.0
        cz = 1.0 + (s*s/(2.0*(m + 1)))*(1 + d)/(1 - d)/m
        out[:, i] = r[i][None, :]**ns*(1 + cz)/(2*nu)
    if wfun is not None:
        out = out*np.array([wfun(s, x) for x in ns[:, 0]])[:, None]
    return out.max(axis=0)

def run(k):
    s = s_of(k); N_out = 800; N_in = max(N_out, int(math.ceil(0.62*s*s)) + 10)
    ri = r_in if s < 150 else r_in[::3]
    wi = WP.trap_w(ri)
    KO = kernels(s, r_out, N_out); KI = kernels(s, ri, N_in)
    Nmax = max(N_out, N_in); Nc_ex = min(Nmax, 4096)
    c0, cvec_o = c_weights(s, Nc_ex)
    if Nmax > Nc_ex:   # PROVED majorant beyond (checked ratio printed below)
        cvec_o = np.concatenate([cvec_o, np.array([c_major(s, n) for n in range(Nc_ex + 1, Nmax + 1)])])
    # sanity: exact c_n <= majorant for large n
    chk = max(cvec_o[n - 1]/c_major(s, n) for n in range(max(3, int(3*s)), Nc_ex))
    res = {}
    for row in ['d', 'b']:
        for slot in ['G', 'm']:
            tab = []
            for j0 in range(0, 10):          # N_c <= 512 < N_out = 800 (the low part is summed exactly, no tail)
                Nc = 2**j0
                cS = 0.0; cH = 0.0
                for (KK, r, w, N) in [(KO, r_out, w_out, N_out), (KI, ri, wi, N_in)]:
                    Ar = np.abs(KK['Ar_T'] + KK['Ar_D']); At = np.abs(KK['Ath_T'] + KK['Ath_D'])
                    cw = cvec_o[:N][:, None] if row == 'b' else 1.0
                    Arw, Atw = Ar*cw, At*cw
                    # low part, Parseval, sup datum
                    if Nc > 1:
                        low = np.sqrt(2*np.sum(Arw[:Nc - 1]**2 + Atw[:Nc - 1]**2, axis=0))
                        cS += np.sum(low*Lsup(slot, r)*w)
                    # high part, dyadic blocks
                    hH, hS = hprof(slot, r)
                    for j in range(j0, J):
                        lo, hi = 2**j, 2**(j + 1) - 1
                        mx = np.zeros_like(r)
                        if lo <= N:
                            e = min(hi, N)
                            mx = Arw[lo - 1:e].max(axis=0) + Atw[lo - 1:e].max(axis=0)
                        if hi > N:
                            mx = np.maximum(mx, blockmax_tail(s, r, lo, hi, N, c_major if row == 'b' else None))
                        cH += beta(j)*np.sum(mx*hH*w); cS += beta(j)*np.sum(mx*hS*w)
                # n = 0
                if slot == 'G':
                    a0 = (s + 2)/(nu*s*s)
                else:
                    a0 = (s + 2)*2*(7/math.sqrt(2))/(nu*s*s)
                if row == 'd':
                    fac = pref*nu*s; cS_tot = fac*(cS + a0); cH_tot = fac*cH
                else:
                    cS_tot = cS + c0*a0; cH_tot = cH
                tab.append((Nc, cS_tot, cH_tot))
            res[(row, slot)] = tab
    return s, res, chk

if __name__ == "__main__":
    print("Omega = %.2f, alpha = 3/4, B_alpha(check) = %.5f, pref = %.3f" % (OM, Bal, pref))
    ths = [0.0893, 0.19]
    ks = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [26, 100, 287, 1000]
    for k in ks:
        t0 = time.time()
        s, res, chk = run(k)
        print("\n=== k = %d (s = %.2f), %.0f s; max exact c_n / majorant (n >= 3s) = %.3f" % (k, s, time.time() - t0, chk))
        for key in [('d', 'G'), ('d', 'm'), ('b', 'G'), ('b', 'm')]:
            print("  row %s, slot %s:   N_c  coef_S  coef_H  | block = max(coef_S, coef_H/theta) at theta = %s" % (key[0], key[1], ths))
            best = {th: (1e99, None) for th in ths}
            for (Nc, cS, cH) in res[key]:
                vals = [max(cS, cH/th) for th in ths]
                for th, v in zip(ths, vals):
                    if v < best[th][0]: best[th] = (v, Nc)
                print("        %5d %8.0f %8.0f  | %s" % (Nc, cS, cH, "  ".join("%8.0f" % v for v in vals)))
            print("     BEST: " + ";  ".join("theta=%.4f: %.0f at N_c=%d" % (th, best[th][0], best[th][1]) for th in ths))

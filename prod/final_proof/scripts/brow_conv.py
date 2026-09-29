# 44 §3-§5: b row of the wall layer by the ANGULAR-CONVOLUTION (Hölder-kernel) route.
#
#   b_wall = sup_{r_e >= 1} sup_theta W(r_e,theta) |grad omega_l(r_e,theta)|,  omega_l = sum_n a_n g_|n|(r) e^{in theta}
#   grad omega_l(r_e, .) = int d rho  sum_comp  K^{.,comp}_{r_e,rho} *_theta F_comp(rho, .)
#   K^{c,comp}(phi) = sum_{n != 0} C^{c,comp}_n e^{in phi},  C^{c,comp}_n = grad^c_n(r_e) A^comp_n(rho)   (39 Lemma K)
#
# Per (r_e, rho) the mode vector is split  C_n = chi_n C^L_n + P_n,  chi_n = 1 - exp(-n/N_c)  (N_c chosen per rho; N_c = inf -> chi = 0):
#   * C^L_n = explicit Laplace-limit (n >> s) kernel (44 §2) -> closed-form angular kernel K^L_chi; charged to the tangential
#     Hölder datum h(rho) via   |K*F(theta)| = |int K(phi)(F(theta-phi)-F(theta))| <= h int |K(phi)| |phi|^alpha dphi/2pi
#     (zero mean: n != 0).  NO Bernstein, no B_alpha: this is the CZ estimate done in physical angle.
#   * P_n = C_n - chi_n C^L_n (exact, n <= N(rho)) -> Parseval per circle against the SUP datum ||F(rho,.)||_{L^2};
#     n > N(rho): closed-form sum of the envelope of C^L times (e^{-n/N_c} + eps_n), eps_n = eps0 N/n (eps0 measured at n = N:
#     INDICATIVE extrapolation, see 44 §3.4).
# Slots: G (flux) and m (Omega-class; Piola shell with the crude 19.5 of 24 §1.6 or the sharp angular constant of 44 §1).
# FLOAT (INDICATIVE).  Usage: python3 brow_conv.py [Omega] [k1,k2,..] [shell: crude|sharp]      (~2-4 min per k)
import sys, math, time
import numpy as np
from scipy.special import kve
from wallblock_kernels import kernels, nu, kap, K_ratios
import wallblock_parseval as WP

OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
WP.OM = OM
KS = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [26]
SHELL = sys.argv[3] if len(sys.argv) > 3 else 'sharp'
al = 0.75; TH = 0.0893
NP = 4096                                   # exact modes near the wall
NCL = [None] + [2**j for j in range(0, 13, 1)]  # None = pure Parseval (N_c = inf)
RE = [1.0, 1.0 + 1e-3, 1.0 + 1e-2, 1.1, 1.5]
def s_of(k): return math.sqrt(abs(k)*OM/nu)
def Wmax(r): return math.sqrt((1 + r)*(1 + 2*r))

# ---------------- data profiles -------------------------------------------------------------------
def Lsup(slot, r): return WP.L_flux(r) if slot == 'G' else WP.L_m(r)
def h_ext_m(R):   # exterior m-slot angular Hölder profile (39 §4), per H_m and per S_m
    sq = np.sqrt(1 + R)
    return R**al/sq, (1.71*(2*R)**(1 - al)*R**al/sq + 1.34)/sq
def hprof(slot, r):
    if slot == 'G':
        ra = np.where(r >= 1, r**al, r**(-al)); z = np.where(r < 1, np.clip(2*r - 1, 0, 1), 1.0)
        return z*ra/(1 + r), z*(3.42*ra + 1.34)/(1 + r)
    z = np.clip((r - 0.8)/0.2, 0, 1)
    hHo, hSo = h_ext_m(np.maximum(r, 1.0))
    if SHELL == 'crude':
        hHi = z*19.5/math.sqrt(2); hSi = hHi
    else:   # 44 §1: angles are preserved by phi_1, phi_2 and the Piola matrices are constant in the polar frame on circles
        rr = np.clip(r, 0.8, 1.0)
        a1H, a1S = h_ext_m(1/rr); a2H, a2S = h_ext_m(1/rr**2)
        hHi = z*(3*rr**-2*a1H + 4*rr**-3*a2H); hSi = z*(3*rr**-2*a1S + 4*rr**-3*a2S)
    return np.where(r >= 1, hHo, hHi), np.where(r >= 1, hSo, hSi)

# ---------------- evaluation-side gradients grad_n(r_e), n = 0..N ---------------------------------
def grad_at(s, re, N):
    k = kap(s); z = np.array([k*re])
    pz = K_ratios(z, N + 1)[:, 0]; pk = K_ratios(np.array([k]), N + 1)[:, 0]
    lg0 = np.log(kve(0, z[0])/kve(0, k)) - (z[0] - k)
    lg = np.concatenate([[lg0], lg0 + np.cumsum(np.log(pz[0:N]) - np.log(pk[0:N]))])
    n = np.arange(0, N + 1)
    g = np.exp(lg); gp = g*(n/re - k*pz[0:N + 1])
    gp[0] = g[0]*(-k*pz[0])
    return gp, 1j*n*g/re          # (d_r, (1/r) d_theta) of g_n e^{in theta}, n >= 0

# ---------------- closed forms: sum_{n>=1} n^j z^n --------------------------------------------------
def Sj(z):
    o = 1 - z
    return z/o, z/o**2, z*(1 + z)/o**3
def lead_coeffs(re, rho):
    """C^L_n = (x^n/(2 nu re)) * [p_rr(n), p_rt(n), p_tr(n), p_tt(n)] as polynomial coefficient lists (c1 n + c2 n^2),
    x = 1/(re rho) (rho > 1) or rho/re (rho < 1).  Signs sigma for n<0: rr +, rt -, tr -, tt +."""
    out = rho > 1
    a = np.where(out, 2*rho*rho - 1, 0.0); b = np.where(out, rho*rho - 1, 0.0)
    # rho < 1: C_rr = -n, C_rt = i n, C_tr = i n, C_tt = n  (a=1,b=0 in the formulas below reproduces this)
    a = np.where(out, a, 1.0)
    x = np.where(out, 1/(re*rho), rho/re)
    P = {'rr': (-a, b), 'rt': (1j*np.ones_like(a), 1j*b), 'tr': (1j*a, -1j*b), 'tt': (np.ones_like(a), b)}
    return x, P, a, b
SIG = {'rr': 1, 'rt': -1, 'tr': -1, 'tt': 1}

PHI_N = 400
def Hcost(re, rho, Nc):
    return np.concatenate([_Hcost(re, rho[i:i + 400], Nc) for i in range(0, rho.size, 400)])
def _Hcost(re, rho, Nc):
    """(1/2pi) int_{-pi}^{pi} (|K^{.,r}| + |K^{.,th}|) |phi|^alpha dphi for the tapered leading kernel, per rho (vector)."""
    x, P, a, b = lead_coeffs(re, rho)
    q = math.exp(-1.0/Nc)
    d = np.maximum(1 - x, 1e-15)
    lo = np.log(d*1e-4); hi = math.log(math.pi)
    phi = np.exp(lo[:, None] + (hi - lo)[:, None]*np.linspace(0, 1, PHI_N)[None, :])
    phi = np.concatenate([np.zeros((rho.size, 1)), phi], axis=1)
    pref = 1/(2*nu*re)
    comps = {}
    for key, (c1, c2) in P.items():
        val = 0
        for xx, sgn in [(x, 1.0), (x*q, -1.0)]:
            z = xx[:, None]*np.exp(1j*phi)
            S0, S1, S2 = Sj(z)
            Pz = c1[:, None]*S1 + c2[:, None]*S2
            zc = np.conj(z)
            S0c, S1c, S2c = Sj(zc)
            Pzc = c1[:, None]*S1c + c2[:, None]*S2c
            val = val + sgn*(Pz + SIG[key]*Pzc)
        comps[key] = pref*val
    Kr = np.sqrt(np.abs(comps['rr'])**2 + np.abs(comps['tr'])**2)   # column comp = r
    Kt = np.sqrt(np.abs(comps['rt'])**2 + np.abs(comps['tt'])**2)   # column comp = theta
    f = (Kr + Kt)*phi**al
    return 2*np.trapezoid(f, phi, axis=1)/(2*math.pi)

def tailpow(w, m, kmax=4):
    """T_k = sum_{n>=m} n^k w^n, k=0..kmax (closed form via Li_{-i})."""
    w = np.asarray(w, float); o = 1 - w
    L = [1/o, w/o**2, w*(1 + w)/o**3, w*(1 + 4*w + w*w)/o**4, w*(1 + 11*w + 11*w*w + w**3)/o**5]
    from math import comb
    wm = w**m
    return [wm*sum(comb(kk, i)*float(m)**(kk - i)*L[i] for i in range(kk + 1)) for kk in range(kmax + 1)]

def run(k):
    """returns s and, per r_e, the per-rho coefficient arrays cS[Nc] (Parseval, per unit ||F||_2) and cH[Nc] (Hölder kernel)."""
    s = s_of(k)
    rho = np.concatenate([WP.r_in, WP.r_out]); wts = np.concatenate([WP.w_in, WP.w_out])
    lnr = np.abs(np.log(rho))
    Nrho = np.minimum(NP, np.maximum(64, np.ceil(80/lnr))).astype(int)
    groups = []
    for N in np.unique(Nrho):
        idx = np.where(Nrho == N)[0]
        for c0 in range(0, idx.size, 400):
            ii = idx[c0:c0 + 400]
            KK = kernels(s, rho[ii], N)
            groups.append((ii, N, KK['Ar_T'] + KK['Ar_D'], KK['Ath_T'] + KK['Ath_D']))
    out = []
    NCf = [Nc for Nc in NCL if Nc]
    for re in RE:
        gr, gt = grad_at(s, re, NP)
        cH = {None: np.zeros(rho.size)}
        for Nc in NCf: cH[Nc] = Hcost(re, rho, Nc)
        cS = {Nc: np.zeros(rho.size) for Nc in NCL}
        eps_rec = 0.0
        for (ii, N, Ar, At) in groups:
            n = np.arange(1, N + 1)[:, None].astype(float)
            C = {'rr': gr[1:N+1, None]*Ar, 'rt': gr[1:N+1, None]*At, 'tr': gt[1:N+1, None]*Ar, 'tt': gt[1:N+1, None]*At}
            x, P, a, b = lead_coeffs(re, rho[ii])
            xn = np.exp(n*np.log(x)[None, :])/(2*nu*re)
            CL = {key: (c1[None, :]*n + c2[None, :]*n*n)*xn for key, (c1, c2) in P.items()}
            X0 = sum(np.abs(C[key])**2 for key in C)
            X1 = sum((C[key]*np.conj(CL[key])).real for key in C)
            X2 = sum(np.abs(CL[key])**2 for key in C)
            R2 = X0 - 2*X1 + X2
            env2 = 2*n*n*((np.abs(a)[None, :] + n*b[None, :])**2 + (1 + n*b[None, :])**2)*xn**2
            eps0 = np.sqrt(np.max(np.maximum(R2[-8:], 0)/np.maximum(env2[-8:], 1e-300), axis=0))
            nw = (1 - x) < 1e-2
            if nw.any(): eps_rec = max(eps_rec, float(eps0[nw].max()))
            w = x*x; T = tailpow(w, N + 1); A_, B_ = np.abs(a), b
            E2 = (2/(2*nu*re)**2)*((A_**2 + 1)*T[2] + 2*B_*(A_ + 1)*T[3] + 2*B_*B_*T[4])
            E2e = (2/(2*nu*re)**2)*((A_**2 + 1)*T[0] + 2*B_*(A_ + 1)*T[1] + 2*B_*B_*T[2])*(eps0*N)**2
            cS[None][ii] = np.sqrt(2*(X0.sum(0) + (np.sqrt(E2e) + np.sqrt(E2))**2))
            if NCf:
                CH = np.array([1 - np.exp(-n[:, 0]/Nc) for Nc in NCf])          # (nNc, N)
                P2 = X0.sum(0)[None, :] - 2*CH @ X1 + (CH*CH) @ X2
                for j, Nc in enumerate(NCf):
                    tail = (np.sqrt(E2e) + math.exp(-(N + 1)/Nc)*np.sqrt(E2))**2
                    cS[Nc][ii] = np.sqrt(2*np.maximum(P2[j] + tail, 0))
        out.append(dict(re=re, cS=cS, cH=cH, g0=abs(gr[0]), eps=eps_rec))
    return s, rho, wts, out

def assemble(s, rho, wts, out, slot):
    L = Lsup(slot, rho); hH, hS = hprof(slot, rho)
    a0 = (s + 2)/(nu*s*s) if slot == 'G' else (s + 2)*2*(7/math.sqrt(2))/(nu*s*s)
    res = []
    for d in out:
        W = Wmax(d['re']); n0 = W*d['g0']*a0
        best = None
        for mu in np.geomspace(0.05, 20, 41):      # per-rho choice of N_c: minimise S-cost + mu * H-cost/theta
            cost = np.full(rho.size, np.inf); tS = np.zeros(rho.size); tH = np.zeros(rho.size); tP = np.zeros(rho.size)
            pk = np.zeros(rho.size)
            for Nc in NCL:
                cs = d['cS'][Nc]*L + d['cH'][Nc]*hS; chh = d['cH'][Nc]*hH
                c = cs + mu*chh/TH; m = c < cost
                cost[m] = c[m]; tS[m] = cs[m]; tH[m] = chh[m]; tP[m] = (d['cS'][Nc]*L)[m]; pk[m] = Nc if Nc else 0
            S = W*np.sum(tS*wts) + n0; H = W*np.sum(tH*wts); b = max(S, H/TH)
            if best is None or b < best['b']:
                best = dict(re=d['re'], cS=S, cH=H, b=b, n0=n0, pars=W*np.sum(tP*wts), eps=d['eps'], mu=mu,
                            pick=np.median(pk[np.abs(rho - 1) < 1e-2]))
        res.append(best)
    return res

if __name__ == "__main__":
    print("Omega = %.2f, theta* = %.4f, shell = %s, NP = %d" % (OM, TH, SHELL, NP))
    for k in KS:
        t0 = time.time(); s, rho, wts, out = run(k)
        for slot in ['G', 'm']:
            res = assemble(s, rho, wts, out, slot)
            print("\n=== k = %d (s = %.2f) slot %s  [%.0f s]" % (k, s, slot, time.time() - t0))
            for d in res:
                print("  r_e-1 = %-7.3g coef_S %8.1f (Parseval %7.1f, n=0 %5.1f, Hölder-S %7.1f) coef_H %7.1f | b = %8.1f  [eps0 %.1e, N_c median near wall %g]"
                      % (d['re'] - 1, d['cS'], d['pars'], d['n0'], d['cS'] - d['pars'] - d['n0'], d['cH'], d['b'], d['eps'], d['pick']))
            print("  SUP over r_e grid: b(%s) = %.1f" % (slot, max(d['b'] for d in res)))

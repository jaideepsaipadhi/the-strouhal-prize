# 44: b row of the wall layer by the HARMONIC-LEADING-PART split (44 §2-§4).  FLOAT (INDICATIVE).
#
#  omega_l = sum_{n!=0} a_n g_n(r) e^{in th} + a_0 g_0,   a_n = int [A^r_n F_r,n + A^th_n F_th,n] drho   (39 Lemma K)
#  M_n(rho) = Laplace-limit (n >> s) kernel (44 Lemma M):  rho<1: (1, -i sg) rho^m/(2nu);
#            rho>1: ([2rho^2-1 - m(rho^2-1)], -i sg [1 + m(rho^2-1)]) rho^-m/(2nu),  m = |n|, sg = sign n.
#  chi_n = 1 - exp(-|n|/N_c(rho))   (per-rho taper; N_c = None -> chi = 0)
#  a^L_n = int chi_n M_n F_n,   a^R_n = a_n - a^L_n
#  U1 = sum a^L_n r^-|n| e^{in th}  (HARMONIC in r>1):  sup_{r>=1} W|grad U1| <= sqrt6 sup_th |grad U1(1,th)|   (44 Lemma MP)
#       |grad U1(1,th0)| <= int drho h(rho) (1/2pi) int ||K(rho,phi)||_op |phi|^alpha dphi      (zero-mean kernel, Hölder datum)
#  U2+U3 = sum [a^R_n g_n + a^L_n (g_n - r^-|n|)] e^{in th}:  Wiener with weights c_n = sup W|grad(g_n e)|,
#       c'_n = sup W|grad((g_n - r^-n) e)|;  per-circle Parseval against the SUP datum.
#       n > N(rho): closed-form tails; |A_n - M_n| <= eps0 (N/n) env(M_n) (eps0 measured at n ~ N: INDICATIVE extrapolation),
#       c_n <= sqrt6(2n + s^2/(n-1)) (39 L5), c'_n <= sqrt6 * 1.25 s^2/(n-1) (44 L6).
#  n = 0: c_0 a_0 as in 39.
# Usage: python3 brow_cz.py [Omega] [k1,k2,..] [NP]      (sandbox under load: ~3-8 min per k)
import sys, math, time
import numpy as np
from scipy.special import kve
from wallblock_kernels import kernels, nu, kap, K_ratios
import wallblock_parseval as WP

OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
WP.OM = OM
KS = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [26]
NP = int(sys.argv[3]) if len(sys.argv) > 3 else 2048
al = 0.75; TH = 0.0893; SQ6 = math.sqrt(6.0)
NCL = [None] + [2**j for j in range(0, int(math.log2(NP)) + 1)]
def s_of(k): return math.sqrt(abs(k)*OM/nu)

# ---------------- data profiles (39 §4; m-shell sharp, 44 §1) -----------------------------------
def Lsup(slot, r): return WP.L_flux(r) if slot == 'G' else WP.L_m(r)
def Lw(R): return np.sqrt(1.0/((1 + R)*np.sqrt(1 + 2*R)))
def shell_P2(r):
    """44 Lemma P2: m-slot Piola shell, sup datum split as  F = z[(3r^-2 - 2r^-3 D) m(R1) + 2r^-3 D (m(R1) - m(R2))],
    D = diag(1, 2) (polar), R1 = 1/r, R2 = r^-2.  Returns per-circle (L2_S, L2_H, sup_S, sup_H) per unit S_m, H_m."""
    rr = np.clip(r, 0.8, 1.0); z = np.clip((r - 0.8)/0.2, 0, 1)
    R1 = 1/rr; R2 = rr**-2; dR = R2 - R1
    cs = np.maximum(np.abs(3*rr**-2 - 2*rr**-3), np.abs(4*rr**-3 - 3*rr**-2))
    dS = 4*rr**-3*1.71*dR/(np.sqrt(1 + R1)*np.sqrt(1 + R2)); dH = 4*rr**-3*dR**al/np.sqrt(1 + R2)
    return z*(cs*Lw(R1) + dS), z*dH, z*(cs/np.sqrt(1 + R1) + dS), z*dH
def h_ext_m(R):
    sq = np.sqrt(1 + R)
    return R**al/sq, (1.71*(2*R)**(1 - al)*R**al/sq + 1.34)/sq
def hprof(slot, r, shell='sharp'):
    if slot == 'G':
        ra = np.where(r >= 1, r**al, r**(-al)); z = np.where(r < 1, np.clip(2*r - 1, 0, 1), 1.0)
        return z*ra/(1 + r), z*(3.42*ra + 1.34)/(1 + r)
    z = np.clip((r - 0.8)/0.2, 0, 1)
    hHo, hSo = h_ext_m(np.maximum(r, 1.0))
    if shell == 'crude':
        hHi = z*19.5/math.sqrt(2); hSi = hHi
    else:
        rr = np.clip(r, 0.8, 1.0)
        a1H, a1S = h_ext_m(1/rr); a2H, a2S = h_ext_m(1/rr**2)
        hHi = z*(3*rr**-2*a1H + 4*rr**-3*a2H); hSi = z*(3*rr**-2*a1S + 4*rr**-3*a2S)
    return np.where(r >= 1, hHo, hHi), np.where(r >= 1, hSo, hSi)

# ---------------- weights c_n, c'_n (sup over r_e >= 1 of W |grad(.)|) ----------------------------
def weights(s, N):
    k = kap(s)
    rr = 1 + np.concatenate([[0.0], np.geomspace(1e-7, 80/s, 1200)])
    out_c = np.zeros(N); out_cp = np.zeros(N)
    pk = K_ratios(np.array([k]), N + 1)[:, 0]
    z = k*rr; pz = K_ratios(z, N + 1)
    lg0 = np.log(kve(0, z)/kve(0, k)) - (z - k)
    g0 = np.exp(lg0); c0 = (np.sqrt((1 + rr)*(2*rr + 1))*np.abs(g0*(-k*pz[0]))).max()
    Wm = np.sqrt((1 + rr)*(2*rr + 1))
    lg = lg0.copy()
    for n in range(1, N + 1):
        lg = lg + np.log(pz[n - 1]) - np.log(pk[n - 1])
        g = np.exp(lg); gp = g*(n/rr - k*pz[n])
        out_c[n - 1] = (Wm*np.sqrt(np.abs(gp)**2 + (n*np.abs(g)/rr)**2)).max()
        rn = rr**(-n); d = g - rn; dp = gp + n*rn/rr
        out_cp[n - 1] = (Wm*np.sqrt(np.abs(dp)**2 + (n*np.abs(d)/rr)**2)).max()
    return c0, out_c, out_cp

def Cp_const(N):
    """sup_{n>N} sup_{t>=1} t^{-n/2} (t + n (t-1))  (44 L6), evaluated on grids (monotone in n, -> 2e^{-1/2})."""
    best = 0.0
    for n in np.unique(np.geomspace(max(N, 2), 1e7, 200).astype(int)):
        v = np.geomspace(1e-6, 50, 4000)/n
        best = max(best, float(np.max(np.exp(-n/2*np.log1p(v))*(1 + v + n*v))))
    return best

# ---------------- leading kernel at r_e = 1: Hölder cost per rho ----------------------------------
def Sj(z):
    o = 1 - z
    return z/o, z/o**2, z*(1 + z)/o**3
PHI_N = 500
def lead_ab(rho):
    out = rho > 1
    a = np.where(out, 2*rho*rho - 1, 1.0); b = np.where(out, rho*rho - 1, 0.0)
    x = np.where(out, 1/rho, rho)
    return x, a, b
def Hcost(rho, Nc):
    res = []
    for i in range(0, rho.size, 300):
        res.append(_Hcost(rho[i:i + 300], Nc))
    return np.concatenate(res)
def _Hcost(rho, Nc):
    x, a, b = lead_ab(rho)
    q = math.exp(-1.0/Nc)
    d = np.maximum(1 - x, 1e-15)
    lo = np.log(d*1e-4); hi = math.log(math.pi)
    phi = np.exp(lo[:, None] + (hi - lo)[:, None]*np.linspace(0, 1, PHI_N)[None, :])
    phi = np.concatenate([np.zeros((rho.size, 1)), phi], axis=1)
    # entries (row = output d_r, d_th ; column = datum r, th):
    #  rr: sum (-a m + b m^2) x^m 2cos ;  tt: sum (m + b m^2) x^m 2cos
    #  rt: sum i(m + b m^2) x^m (2i sin) = -2 sum (m + b m^2) x^m sin ; tr: -2 sum (a m - b m^2) x^m sin
    C1 = 0; C2 = 0; S1 = 0; S2 = 0
    for xx, sg in [(x, 1.0), (x*q, -1.0)]:
        z = xx[:, None]*np.exp(1j*phi)
        _, s1, s2 = Sj(z)
        C1 = C1 + sg*2*s1.real; C2 = C2 + sg*2*s2.real; S1 = S1 + sg*2*s1.imag; S2 = S2 + sg*2*s2.imag
    A = a[:, None]; B = b[:, None]
    rr_ = -A*C1 + B*C2; tt_ = C1 + B*C2; rt_ = -(S1 + B*S2); tr_ = -(A*S1 - B*S2)
    T = rr_**2 + rt_**2 + tr_**2 + tt_**2; D = rr_*tt_ - rt_*tr_
    op = np.sqrt(np.maximum((T + np.sqrt(np.maximum(T*T - 4*D*D, 0)))/2, 0))/(2*nu)
    f = op*phi**al
    return 2*np.trapezoid(f, phi, axis=1)/(2*math.pi)

def tailpow(w, m, kmax=4):
    w = np.asarray(w, float); o = 1 - w
    L = [1/o, w/o**2, w*(1 + w)/o**3, w*(1 + 4*w + w*w)/o**4, w*(1 + 11*w + 11*w*w + w**3)/o**5]
    from math import comb
    wm = w**m
    return [wm*sum(comb(kk, i)*float(m)**(kk - i)*L[i] for i in range(kk + 1)) for kk in range(kmax + 1)]

def run(k, verbose=True):
    s = s_of(k); t0 = time.time()
    rho = np.concatenate([WP.r_in, WP.r_out]); wts = np.concatenate([WP.w_in, WP.w_out])
    Nrho = np.minimum(NP, np.maximum(64, np.ceil(80/np.abs(np.log(rho))))).astype(int)
    c0, cn, cpn = weights(s, NP)
    Cp = Cp_const(64)
    maj_c = np.array([SQ6*(2*n + s*s/(n - 1.0)) if n > 1 else np.inf for n in range(1, NP + 1)])
    maj_cp = np.array([SQ6*Cp*s*s/(n - 1.0) if n > 1 else np.inf for n in range(1, NP + 1)])
    chk = dict(c=float(np.max((cn/maj_c)[int(3*s):])), cp=float(np.max((cpn/maj_cp)[max(2, int(s)):])))
    if verbose: print("  weights done %.0f s; c0 = %.3g, c_1 = %.3g, c'_1 = %.3g; max exact/majorant: c %.3f (n>=3s), c' %.3f (n>=s); C' = %.4f"
                      % (time.time() - t0, c0, cn[0], cpn[0], chk['c'], chk['cp'], Cp), flush=True)
    NCf = [Nc for Nc in NCL if Nc]
    PS = {Nc: np.zeros(rho.size) for Nc in NCL}     # Parseval kernel norm (per unit ||F||_2)
    eps_near = 0.0
    for N in np.unique(Nrho):
        idx = np.where(Nrho == N)[0]
        for c_ in range(0, idx.size, 300):
            ii = idx[c_:c_ + 300]; r = rho[ii]
            KK = kernels(s, r, N)
            Ar = KK['Ar_T'] + KK['Ar_D']; At = KK['Ath_T'] + KK['Ath_D']
            n = np.arange(1, N + 1)[:, None].astype(float)
            x, a, b = lead_ab(r)
            xn = np.exp(n*np.log(x)[None, :])/(2*nu)
            Mr = (a[None, :] - n*b[None, :])*xn; Mt = -1j*(1 + n*b[None, :])*xn
            env = np.sqrt((np.abs(a)[None, :] + n*b[None, :])**2 + (1 + n*b[None, :])**2)*xn
            dR = np.abs(Ar - Mr); dT = np.abs(At - Mt)
            eps0 = np.max(np.sqrt(dR[-8:]**2 + dT[-8:]**2)/np.maximum(env[-8:], 1e-300), axis=0)
            nw = np.abs(r - 1) < 1e-2
            if nw.any(): eps_near = max(eps_near, float(eps0[nw].max()))
            cc = cn[:N, None]; ccp = cpn[:N, None]
            w = x*x; A_, B_ = np.abs(a), b
            T = tailpow(w, N + 1)
            gam = SQ6*(2 + s*s/(N*(N + 1.0)))
            # tail pieces (sqrt of sum of squares over n > N), per component env^2 = x^2n[(A+nB)^2 + (1+nB)^2]/(2nu)^2
            def envsum(TT, sh):  # sum n^sh x^2n [(A+nB)^2+(1+nB)^2]
                return (A_**2 + 1)*TT[sh] + 2*B_*(A_ + 1)*TT[sh + 1] + 2*B_*B_*TT[sh + 2]
            tA = gam*eps0*N*np.sqrt(envsum(T, 0))/(2*nu)
            tC = SQ6*Cp*s*s/N*np.sqrt(envsum(T, 0))/(2*nu)
            # N_c = None: kernel c_n |A_n| + 0 ; tail c_n |A_n| <= c_n (|M| + |A-M|)
            k2 = (cc*np.abs(Ar))**2 + (cc*np.abs(At))**2
            tM = gam*np.sqrt(envsum(tailpow(w, N + 1, 4), 2))/(2*nu) if False else None
            TM = gam*np.sqrt(np.maximum((A_**2 + 1)*T[2] + 2*B_*(A_ + 1)*T[3] + 2*B_*B_*T[4], 0))/(2*nu)
            PS[None][ii] = np.sqrt(2*k2.sum(0)) + math.sqrt(2)*(TM + tA)
            for Nc in NCf:
                ch = (1 - np.exp(-n/Nc))
                kr = cc*np.abs(Ar - ch*Mr) + ccp*ch*np.abs(Mr)
                kt = cc*np.abs(At - ch*Mt) + ccp*ch*np.abs(Mt)
                wq = w*math.exp(-2.0/Nc); Tq = tailpow(wq, N + 1)
                tB = gam*np.sqrt(np.maximum((A_**2 + 1)*Tq[2] + 2*B_*(A_ + 1)*Tq[3] + 2*B_*B_*Tq[4], 0))/(2*nu)
                PS[Nc][ii] = np.sqrt(2*(kr**2 + kt**2).sum(0)) + math.sqrt(2)*(tA + tB + tC)
    HC = {None: np.zeros(rho.size)}
    for Nc in NCf: HC[Nc] = SQ6*Hcost(rho, Nc)
    if verbose: print("  kernels+costs done %.0f s; eps0 near wall (|rho-1|<1e-2) max %.2e" % (time.time() - t0, eps_near), flush=True)
    return dict(s=s, rho=rho, wts=wts, PS=PS, HC=HC, c0=c0, eps=eps_near, chk=chk)

def assemble(R, slot, shell='sharp'):
    s, rho, wts = R['s'], R['rho'], R['wts']
    L = Lsup(slot, rho); hH, hS = hprof(slot, rho, 'crude' if shell == 'crude' else 'sharp')
    LH = np.zeros_like(rho); n0H = 0.0
    if slot == 'G':
        a0 = (s + 2)/(nu*s*s)
    elif shell != 'P2':
        a0 = (s + 2)*2*(7/math.sqrt(2))/(nu*s*s)
    else:
        LS2, LH2, sS, sH = shell_P2(rho)
        L = np.where(rho < 1, LS2, L); LH = np.where(rho < 1, LH2, 0.0)
        a0 = (s + 2)*2*max(1/math.sqrt(2), float(sS.max()))/(nu*s*s)
        n0H = R['c0']*(s + 2)*2*float(sH.max())/(nu*s*s)
    n0 = R['c0']*a0
    best = None
    for mu in np.geomspace(0.02, 50, 60):
        cost = np.full(rho.size, np.inf); tS = np.zeros(rho.size); tH = np.zeros(rho.size)
        tP = np.zeros(rho.size); tU = np.zeros(rho.size); pk = np.zeros(rho.size)
        for Nc in NCL:
            cs = R['PS'][Nc]*L + R['HC'][Nc]*hS; chh = R['HC'][Nc]*hH + R['PS'][Nc]*LH
            c = cs + mu*chh/TH; m = c < cost
            cost[m] = c[m]; tS[m] = cs[m]; tH[m] = chh[m]; tP[m] = (R['PS'][Nc]*L)[m]
            tU[m] = (R['HC'][Nc]*(hS + hH/TH))[m]; pk[m] = Nc if Nc else -1
        S = np.sum(tS*wts) + n0; H = np.sum(tH*wts) + n0H; b = max(S, H/TH)
        if best is None or b < best['b']:
            best = dict(cS=S, cH=H, b=b, n0=n0, pars=np.sum(tP*wts), mu=mu,
                        pick=np.median(pk[np.abs(rho - 1) < 1e-3]), U1=np.sum(tU*wts),
                        shellH=np.sum((tH*wts)[(rho < 1)]))
    return best

if __name__ == "__main__":
    print("Omega = %.2f, theta* = %.4f, NP = %d" % (OM, TH, NP), flush=True)
    for k in KS:
        t0 = time.time(); R = run(k)
        for slot, shell in [('G', 'sharp'), ('m', 'crude'), ('m', 'sharp'), ('m', 'P2')]:
            d = assemble(R, slot, shell)
            print("=== k = %d (s = %.2f) slot %s shell %-5s: coef_S %8.1f (Parseval %7.1f, n=0 %6.1f) coef_H %7.1f (r<1: %6.1f) | b = %8.1f   [U1 total %.0f, N_c med near wall %g]"
                  % (k, R['s'], slot, shell, d['cS'], d['pars'], d['n0'], d['cH'], d['shellH'], d['b'], d['U1'], d['pick']), flush=True)
        print("  (%.0f s)" % (time.time() - t0), flush=True)

# 44 §3: b row of the wall layer, PER-OUTPUT-RADIUS angular-kernel route (improves brow_cz).  FLOAT (INDICATIVE).
#
#  omega_l(r_e,.) gradient = U1 (harmonic Laplace-limit part, 44 Lemma MP + Hölder, as brow_cz)
#                          + R(r_e,.) = int drho  K_{r_e,rho} *_theta F(rho,.),
#  K_{r_e,rho}(phi) = sum_{0<|n|<=N} C_n e^{in phi},  C_n = grad_n g_n(r_e) (x) A_n(rho) - chi_n grad_n(r_e^-|n|) (x) M_n(rho)
#  (exact per-r_e coefficients instead of 39's Wiener weights c_n = sup_{r_e}).  Per (r_e, rho) the cheapest of
#     (i)   weighted Young:   sup_th W(r_e,th) int |K(phi)|_op wF(rho, th-phi) dphi/2pi   x S     (sup datum, no Parseval)
#     (ii)  Cauchy-Schwarz:   Wmax(r_e) (sum |C_n|_F^2)^1/2 ||wF(rho,.)||_2               x S
#     (iii) Hölder (zero mean): Wmax(r_e) int |K(phi)|_op |phi|^alpha dphi/2pi          x h(rho)
#  modes n > N: brow_cz closed-form Parseval tails (weights sup over r_e, PROVED majorants; eps0 extrapolation INDICATIVE).
#  n = 0: as 39/brow_cz.  b = max_{r_e in grid} max(coef_S, coef_H/theta).
# Usage: python3 brow_l1.py [Omega] [k1,k2,..] [NP] [slots: G,mP2,msharp] [epsfac]
import sys, math, time
args = sys.argv[1:]
OM = float(args[0]) if len(args) > 0 else 0.42
KS = [int(x) for x in args[1].split(',')] if len(args) > 1 else [26]
NP = int(args[2]) if len(args) > 2 else 2048
SLOTS = args[3].split(',') if len(args) > 3 else ['G', 'mP2']
EPSF = float(args[4]) if len(args) > 4 else 2.0   # safety x2 on the eps0 extrapolation (brow_eps_check.log)
sys.argv = ['brow_cz', str(OM), '26', str(NP)]
import numpy as np
from scipy.special import kve
import brow_cz as B
import wallblock_parseval as WP
from wallblock_kernels import kernels, nu, kap, K_ratios
WP.OM = OM
al = 0.75; TH = 0.0893; SQ6 = math.sqrt(6.0)
NCL = [None] + [2**j for j in range(0, 12)]
RE_S = [float(v) for v in (args[5].split(',') if len(args) > 5 else ['0', '0.3'])]   # r_e = 1 + t/s
RE_ABS = [1.5]
THIN = int(args[6]) if len(args) > 6 else 1
def ncl_for(s):
    j0 = int(round(math.log2(s)))
    return [None] + [2**j for j in range(max(0, j0 - 3), min(j0 + 6, 12))]

def Wsq(r, th): return (1 + r)*(1 + r - r*np.cos(th))

def wF(slot, rho, th):
    """pointwise sup-data profile |F(rho,th)| <= S*wS + H*wH (per unit S, H)."""
    rho = rho[:, None]
    if slot == 'G':
        z = np.where(rho < 1, np.clip(2*rho - 1, 0, 1), np.where(rho > 100, 1.05, 1.0))
        return z/Wsq(rho, th), np.zeros((rho.shape[0], th.size))
    ext = np.where(rho > 100, 1.05, 1.0)/np.sqrt(Wsq(np.maximum(rho, 1.0), th))
    if slot == 'msharp':      # crude Piola sup (3r^-2+4r^-3) at the reflected point, as 39/brow_cz 'sharp'
        rr = np.clip(rho, 0.8, 1.0); z = np.clip((rho - 0.8)/0.2, 0, 1)
        sh = z*(3/rr**2 + 4/rr**3)/np.sqrt(Wsq(1/rr, th))
        return np.where(rho >= 1, ext, sh), np.zeros_like(ext*th)
    # P2 (44 Lemma P2)
    rr = np.clip(rho, 0.8, 1.0); z = np.clip((rho - 0.8)/0.2, 0, 1)
    R1 = 1/rr; R2 = rr**-2; dR = R2 - R1
    cs = np.maximum(np.abs(3*rr**-2 - 2*rr**-3), np.abs(4*rr**-3 - 3*rr**-2))
    dS = 4*rr**-3*1.71*dR/(np.sqrt(1 + R1)*np.sqrt(1 + R2)); dH = 4*rr**-3*dR**al/np.sqrt(1 + R2)
    shS = z*(cs/np.sqrt(Wsq(R1, th)) + dS); shH = z*dH + 0*th
    return np.where(rho >= 1, ext, shS), np.where(rho >= 1, 0.0, shH)

def grads_at(s, re, N):
    """(G_r, G_t) = (g_n'(re), i n g_n(re)/re), n = 1..N; and harmonic (H_r, H_t) = grad r^-n."""
    k = kap(s); n = np.arange(1, N + 1)
    pk = K_ratios(np.array([k]), N + 1)[:, 0]
    if re == 1.0:
        g = np.ones(N, complex); pz = pk
    else:
        z = np.array([k*re]); pz = K_ratios(z, N + 1)[:, 0]
        lg0 = np.log(kve(0, z[0])/kve(0, k)) - (z[0] - k)
        g = np.exp(lg0 + np.cumsum(np.log(pz[0:N]) - np.log(pk[0:N])))
    gp = g*(n/re - k*pz[1:N + 1])
    rn = re**(-n.astype(float))
    return gp, 1j*n*g/re, -n*rn/re, 1j*n*rn/re

def opnorm(a, b, c, d):
    T = np.abs(a)**2 + np.abs(b)**2 + np.abs(c)**2 + np.abs(d)**2
    D = np.abs(a*d - b*c)
    return np.sqrt(np.maximum(0.5*(T + np.sqrt(np.maximum(T*T - 4*D*D, 0))), 0))

def run(k, slots):
    s = B.s_of(k); t0 = time.time()
    rho = np.concatenate([WP.r_in, WP.r_out])
    if THIN > 1:    # keep |rho-1| < 0.05 fully, thin the rest (trapezoid weights recomputed)
        keep = (np.abs(rho - 1) < 0.05) | (np.arange(rho.size) % THIN == 0)
        keep[0] = keep[-1] = True
        ri = rho[keep & (rho < 1)]; ro = rho[keep & (rho > 1)]
        rho = np.concatenate([ri, ro]); wts = np.concatenate([WP.trap_w(ri), WP.trap_w(ro)])
    else:
        wts = np.concatenate([WP.w_in, WP.w_out])
    Nrho = np.minimum(NP, np.maximum(64, np.ceil(80/np.abs(np.log(rho))))).astype(int)
    c0f, cn, cpn = B.weights(s, NP)
    x_ = s/math.sqrt(2); kk_ = kap(s)
    c0 = SQ6*s*kve(1, x_)*math.exp(-x_)/abs(kve(0, kk_)*np.exp(-kk_))   # 44 Lemma C0 (PROVED closed form; arb in brow_c01.py)
    print('  c0: float sup %.4g, closed-form bound %.4g' % (c0f, c0), flush=True)
    Cp = B.Cp_const(64)
    RE = [1 + t/s for t in RE_S] + RE_ABS
    GR = {re: grads_at(s, re, NP) for re in RE}
    # per (slot, r_e, Nc): arrays over rho of (S-cost, H-cost) for routes; U1 Hölder cost per Nc
    HC = {Nc: SQ6*B.Hcost(rho, Nc) for Nc in ncl_for(s) if Nc}
    nR = len(RE)
    rem = {sl: {Nc: np.full((nR, 3, 2, rho.size), np.inf) for Nc in NCL} for sl in slots}   # route (i,ii,iii) x (S,H)
    tail = {Nc: np.zeros(rho.size) for Nc in NCL}
    epsmax = 0.0
    for N in np.unique(Nrho):
        idx = np.where(Nrho == N)[0]
        M = 1 << int(math.ceil(math.log2(4*N)))
        th = 2*np.pi*np.arange(M)/M; phw = np.abs(np.angle(np.exp(1j*th)))
        for c_ in range(0, idx.size, 24):
            ii = idx[c_:c_ + 24]; r = rho[ii]; m = r.size
            KK = kernels(s, r, N)
            Ar = (KK['Ar_T'] + KK['Ar_D']).T; At = (KK['Ath_T'] + KK['Ath_D']).T      # (m, N)
            n = np.arange(1, N + 1)[None, :].astype(float)
            x, a, b = B.lead_ab(r)
            xn = np.exp(n*np.log(x)[:, None])/(2*nu)
            Mr = (a[:, None] - n*b[:, None])*xn; Mt = -1j*(1 + n*b[:, None])*xn
            env = np.sqrt((np.abs(a)[:, None] + n*b[:, None])**2 + (1 + n*b[:, None])**2)*xn
            eps0 = EPSF*np.max(np.sqrt(np.abs(Ar - Mr)[:, -8:]**2 + np.abs(At - Mt)[:, -8:]**2)/np.maximum(env[:, -8:], 1e-300), axis=1)
            # tails (brow_cz formulas; transpose conventions)
            w = x*x; A_, B_ = np.abs(a), b
            T = B.tailpow(w, N + 1)
            gam = SQ6*(2 + s*s/(N*(N + 1.0)))
            def envsum(TT, sh): return (A_**2 + 1)*TT[sh] + 2*B_*(A_ + 1)*TT[sh + 1] + 2*B_*B_*TT[sh + 2]
            tA = gam*eps0*N*np.sqrt(envsum(T, 0))/(2*nu)
            tC = SQ6*Cp*s*s/N*np.sqrt(envsum(T, 0))/(2*nu)
            TM = gam*np.sqrt(np.maximum((A_**2 + 1)*T[2] + 2*B_*(A_ + 1)*T[3] + 2*B_*B_*T[4], 0))/(2*nu)
            tail[None][ii] = math.sqrt(2)*(TM + tA)
            wS = {}; wH = {}; l2S = {}; l2H = {}
            for sl in slots:
                a1, a2 = wF(sl, r, th); wS[sl] = a1; wH[sl] = a2
                l2S[sl] = np.sqrt(np.mean(a1*a1, axis=1)); l2H[sl] = np.sqrt(np.mean(a2*a2, axis=1))
                wS[sl] = np.fft.rfft(a1, axis=1); wH[sl] = np.fft.rfft(a2, axis=1)
            for Nc in ncl_for(s):
                if Nc is not None and Nc > 2*N: continue
                if Nc is None and N > 512: continue
                if Nc is None: ch = np.zeros_like(n)
                else:
                    ch = 1 - np.exp(-n/Nc)
                    wq = w*math.exp(-2.0/Nc); Tq = B.tailpow(wq, N + 1)
                    tB = gam*np.sqrt(np.maximum((A_**2 + 1)*Tq[2] + 2*B_*(A_ + 1)*Tq[3] + 2*B_*B_*Tq[4], 0))/(2*nu)
                    tail[Nc][ii] = math.sqrt(2)*(tA + tB + tC)
                for ir, re in enumerate(RE):
                    Gr, Gt, Hr, Ht = [v[None, :N] for v in GR[re]]
                    # entries (out o, in i); n > 0 and the mirrored n < 0 (sign sigma_o sigma_i, sigma_r=+1, sigma_th=-1)
                    E = {}
                    for o, Go, Ho, so in [('r', Gr, Hr, 1), ('t', Gt, Ht, -1)]:
                        for i_, Ai, Mi, si in [('r', Ar, Mr, 1), ('t', At, Mt, -1)]:
                            C = Go*Ai - ch*Ho*Mi
                            full = np.zeros((m, M), complex)
                            full[:, 1:N + 1] = C
                            full[:, M - N:] = (so*si*C)[:, ::-1]
                            E[o + i_] = np.fft.ifft(full, axis=1)*M
                    Kop = opnorm(E['rr'], E['rt'], E['tr'], E['tt'])          # (m, M)
                    frob = np.sqrt(2*sum(np.sum(np.abs(v)**2, axis=1) for v in [Gr*Ar - ch*Hr*Mr, Gr*At - ch*Hr*Mt,
                                                                                  Gt*Ar - ch*Ht*Mr, Gt*At - ch*Ht*Mt]))
                    Wre = np.sqrt(Wsq(re, th))[None, :]; Wmx = math.sqrt((1 + re)*(1 + 2*re))
                    hold = Wmx*np.mean(Kop*phw[None, :]**al, axis=1)
                    Kf = np.fft.rfft(Kop, axis=1)
                    for sl in slots:
                        cvS = np.fft.irfft(Kf*wS[sl], n=M, axis=1)/M
                        youngS = np.max(Wre*cvS, axis=1)
                        if np.any(l2H[sl] > 0):
                            cvH = np.fft.irfft(Kf*wH[sl], n=M, axis=1)/M
                            youngH = np.max(Wre*cvH, axis=1)
                        else: youngH = np.zeros(m)
                        R = rem[sl][Nc]
                        R[ir, 0, 0, ii] = youngS; R[ir, 0, 1, ii] = youngH
                        R[ir, 1, 0, ii] = Wmx*frob*l2S[sl]; R[ir, 1, 1, ii] = Wmx*frob*l2H[sl]
                        R[ir, 2, 0, ii] = -1.0; R[ir, 2, 1, ii] = hold     # -1 flags "use h profile"
            nw = np.abs(r - 1) < 1e-2
            if nw.any(): epsmax = max(epsmax, float(eps0[nw].max()))
    print("  k = %d s = %.2f: kernels/FFT done %.0f s; eps0 near wall %.2e" % (k, s, time.time() - t0, epsmax), flush=True)
    return dict(s=s, rho=rho, wts=wts, RE=RE, rem=rem, tail=tail, HC=HC, c0=c0)

def a0_loc(s, rho, wts, f):
    """44 Lemma A0: |a_0| <= (s+2) sup_{|x|=1} int |G_lam(x-y)| f(|y|) dy <= (s+2) int f(rho) rho I_0(x rho_<) K_0(x rho_>)/nu drho,
    x = s/sqrt2 (|K_0(kappa d)| <= K_0(x d); Graf: (2pi)^-1 int_0^2pi K_0(x d) dth = I_0(x rho_<) K_0(x rho_>))."""
    from scipy.special import ive
    x = s/math.sqrt(2); lo = np.minimum(rho, 1.0); hi = np.maximum(rho, 1.0)
    ker = ive(0, x*lo)*kve(0, x*hi)*np.exp(x*lo - x*hi)/nu
    return (s + 2)*float(np.sum(wts*f*rho*ker))

def assemble(R, sl):
    s, rho, wts = R['s'], R['rho'], R['wts']
    slot = 'G' if sl == 'G' else 'm'
    hH, hS = B.hprof(slot, rho, 'sharp')
    if slot == 'G':
        L = WP.L_flux(rho); LH = 0*rho; a0 = (s + 2)/(nu*s*s); n0H = 0.0
    elif sl == 'msharp':
        L = WP.L_m(rho); LH = 0*rho; a0 = (s + 2)*2*(7/math.sqrt(2))/(nu*s*s); n0H = 0.0
    else:
        LS2, LH2, sS, sH = B.shell_P2(rho)
        L = np.where(rho < 1, LS2, WP.L_m(rho)); LH = np.where(rho < 1, LH2, 0.0)
        a0 = (s + 2)*2*max(1/math.sqrt(2), float(sS.max()))/(nu*s*s)
        n0H = R['c0']*(s + 2)*2*float(sH.max())/(nu*s*s)
    n0_old, n0H_old = R['c0']*a0, n0H
    # localized n = 0 (Lemma A0): radial sup profiles fS, fH of |F(rho, .)|
    if slot == 'G':
        fS = np.where(rho < 1, np.clip(2*rho - 1, 0, 1), np.where(rho > 100, 1.05, 1.0))/(1 + rho); fH = 0*rho
    else:
        rr = np.clip(rho, 0.8, 1.0); z = np.clip((rho - 0.8)/0.2, 0, 1)
        R1 = 1/rr; R2 = rr**-2; dR = R2 - R1
        cs = np.maximum(np.abs(3*rr**-2 - 2*rr**-3), np.abs(4*rr**-3 - 3*rr**-2))
        dS = 4*rr**-3*1.71*dR/(np.sqrt(1 + R1)*np.sqrt(1 + R2)); dH = 4*rr**-3*dR**al/np.sqrt(1 + R2)
        fS = np.where(rho >= 1, np.where(rho > 100, 1.05, 1.0)/np.sqrt(1 + rho), z*(cs/np.sqrt(1 + R1) + dS)); fH = np.where(rho >= 1, 0, z*dH)
    n0 = R['c0']*a0_loc(s, rho, wts, fS); n0H = R['c0']*a0_loc(s, rho, wts, fH)
    print("     %-6s n=0: old %.1f (+H %.1f), localized %.1f (+H %.2f)" % (sl, n0_old, n0H_old, n0, n0H), flush=True)
    worst = None
    for ir, re in enumerate(R['RE']):
        best = None
        for mu in np.geomspace(0.02, 50, 50):
            cost = np.full(rho.size, np.inf); tS = np.zeros(rho.size); tH = np.zeros(rho.size); rt = np.zeros(rho.size); pk = np.zeros(rho.size)
            for Nc in NCL:
                Rm = R['rem'][sl][Nc][ir]
                if Nc not in R['HC'] and Nc is not None: continue
                if not np.isfinite(Rm).any(): continue
                u1S = R['HC'][Nc]*hS if Nc else 0*rho; u1H = R['HC'][Nc]*hH if Nc else 0*rho
                tlS = R['tail'][Nc]*L; tlH = R['tail'][Nc]*LH
                for route in range(3):
                    if route == 2: cS = Rm[2, 1]*hS; cH = Rm[2, 1]*hH
                    else: cS = Rm[route, 0]; cH = Rm[route, 1]
                    S_ = cS + u1S + tlS; H_ = cH + u1H + tlH
                    c = S_ + mu*H_/TH; mk = c < cost
                    cost[mk] = c[mk]; tS[mk] = S_[mk]; tH[mk] = H_[mk]; rt[mk] = route; pk[mk] = Nc if Nc else -1
            S = np.sum(tS*wts) + n0; H = np.sum(tH*wts) + n0H; b = max(S, H/TH)
            if best is None or b < best['b']:
                best = dict(b=b, cS=S, cH=H, re=re, n0=n0, fr=[float(np.sum(wts*(rt == q)*tS)) for q in range(3)],
                            pick=(np.median(pk[np.abs(rho - 1) < 1e-3]), pk.max()))
        if worst is None or best['b'] > worst['b']: worst = best
        print("     %-6s r_e = %.5f: b = %8.1f (coef_S %8.1f, coef_H %7.1f; n=0 %6.1f; S by route young/CS/hold %s; N_c med near wall %g, max %g)"
              % (sl, re, best['b'], best['cS'], best['cH'], n0, ["%.0f" % v for v in best['fr']], best['pick'][0], best['pick'][1]), flush=True)
    return worst

if __name__ == "__main__":
    print("Omega = %.2f, theta* = %.4f, NP = %d, eps factor %g" % (OM, TH, NP, EPSF), flush=True)
    for k in KS:
        R = run(k, SLOTS)
        import pickle; pickle.dump(R, open('brow_l1_R_%s_%d_%d.pkl' % (OM, k, NP), 'wb'))
        for sl in SLOTS:
            d = assemble(R, sl)
            print("=== k = %d (s = %.2f) slot %-6s: b = %8.1f  (coef_S %8.1f, coef_H %7.1f, worst r_e %.4f)"
                  % (k, R['s'], sl, d['b'], d['cS'], d['cH'], d['re']), flush=True)

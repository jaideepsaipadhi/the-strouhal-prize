#!/usr/bin/env python3
"""83_EXTERIOR_NORM: candidate exterior harmonic norms, all exterior-side edge constants, Perron roots, eps thresholds.
FLOAT, INDICATIVE.  Imports 79's a1b_z0z2 (kernel table, C_TA(k) routes) and 78's a4b_ttail (E-hat design, e<-g row),
neither edited.  Usage: python3 scripts/extn_scan.py > scripts/extn_scan.log   (~4-6 min, 2 cores)
Writes scripts/extn_scan.json.

Conventions (83 §1):
  exterior v-slot  ||v||_e = sum over pieces; per harmonic N_k = sup W|v_k| (12), rho = 1 (REFEREE 78-79 (ii)).
  families: L1(beta)  : sum_k (1+|k|)^beta N_k                        (12 as is: beta = 1)
            L2(s)     : (sum_k (1+|k|)^{2s} N_k^2)^{1/2}
            Linf(s)   : sup_k (1+|k|)^s N_k
            HYB(k0,s) : sum_{|k|<=k0} (1+|k|) N_k + (sum_{|k|>k0} ((1+k0)^{1-s}(1+|k|)^s N_k)^2)^{1/2}
  tail T: unweighted l2_k over |k| < K_E (47);  core n_v: l1_k (1+|k|) over |k| < K_c = K_E (BASIS_SPEC);
  E-hat (g): l2_k over |k| >= K_E with per-harmonic weight k^alpha (78).
"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import a1b_z0z2 as B
import a4b_ttail as A

LAM_P = 6.025
_bandT = A.band_T
# 78's Lemma 78-T uses 8 bands of 25 harmonics (needs K > 225); at lower K use the bands that exist (K - 25(n+1) > 0).
A.band_T = lambda K, P, I, nb=8: _bandT(K, P, I, nb=min(nb, (int(K) - 1)//25 - 1))
nu, Om = A.nu, A.Om

# ------------------------------------------------------------------ families
def fam_list():
    F = [('L1', dict(beta=b)) for b in (0.0, 0.5, 1.0)]
    F += [('L2', dict(s=s)) for s in (0.75, 1.0, 1.25, 1.5, 2.0)]
    F += [('Linf', dict(s=s)) for s in (1.5, 2.0)]
    F += [('HYB', dict(k0=k0, s=1.0)) for k0 in (5, 25)]
    F += [('SPLIT', dict(s=s)) for s in (0.75, 1.0)]     # HYB with k0 = K_E - 1 (l1 exactly where the core lives)
    return F

def fname(f, p):
    return f + '(' + ','.join(f'{k}={v:g}' for k, v in p.items()) + ')'

KCTX = {'K': 290}
def piece(f, p, k):
    """(weight, lp) of harmonic k."""
    k = abs(k)
    if f == 'SPLIT':
        k0 = KCTX['K'] - 1
        if k <= k0: return (1 + k), 1
        return (1 + k0)**(1 - p['s'])*(1 + k)**p['s'], 2
    if f == 'L1': return (1 + k)**p['beta'], 1
    if f == 'L2': return (1 + k)**p['s'], 2
    if f == 'Linf': return (1 + k)**p['s'], np.inf
    if f == 'HYB':
        if k <= p['k0']: return (1 + k), 1
        return (1 + p['k0'])**(1 - p['s'])*(1 + k)**p['s'], 2

def alpha_req(f, p):
    """E-hat weight exponent needed for e<-g bounded (78 F3 + REFEREE 78-79 (b)); strict inequalities get +0.25."""
    if f == 'L1': return p['beta'] + 0.5 + 0.25          # sqrt-sum of k^{2(beta - alpha)} (screened Lambda_R)
    return max(0.5, p['s'])                               # sup_k (1+k)^s k^{-alpha} bounded

# ------------------------------------------------------------------ norms of diagonal maps
def fwd_from_l2(f, p, ks, c):
    """|| diag(c_k) : l2 (unweighted, index set ks) -> family ||  = sqrt(A^2 + B^2) (l1 part A, l2/linf part B)."""
    A2, Bs = 0.0, 0.0
    for k, ck in zip(ks, c):
        w, lp = piece(f, p, k)
        if lp == 1: A2 += (w*ck)**2
        else: Bs = max(Bs, w*ck)
    return math.sqrt(A2 + Bs**2)

def rev_to_core(f, p, Kc):
    """|| identity : family -> l1(1+|k|) on |k| < Kc ||  (exterior datum read into core slot; REFEREE 78-79 (a))."""
    rl, s2, sinf = 0.0, 0.0, 0.0
    for k in range(-Kc + 1, Kc):
        w, lp = piece(f, p, k); r = (1 + abs(k))/w
        if lp == 1: rl = max(rl, r)
        elif lp == 2: s2 += r*r
        else: sinf += r
    return max(rl, math.sqrt(s2), sinf)

def core_to_ext(f, p, Kc):
    """|| identity : l1(1+|k|) on |k| < Kc -> family || = sup_k w_k/(1+|k|) (l1 -> lp contraction)."""
    return max(piece(f, p, k)[0]/(1 + abs(k)) for k in range(Kc))

def algebra_const(f, p, Kmax=1500):
    """bilinear constant of the Wiener product in the family (12 Lemma Q' coefficient). Truncated at |k|,|j| <= Kmax."""
    if f == 'L1':
        return 1.0                                        # (1+|k|)^beta submultiplicative, beta >= 0
    ks = np.arange(-Kmax, Kmax + 1)
    if f in ('L2', 'Linf'):
        w = (1 + np.abs(ks))**p['s']
        best = 0.0
        for k in range(0, Kmax + 1, max(1, Kmax//300)):
            j = ks; kj = k - j; m = np.abs(kj) <= Kmax
            wk = (1 + k)**p['s']; r = wk/(w[m]*(1 + np.abs(kj[m]))**p['s'])
            v = math.sqrt(np.sum(r**2)) if f == 'L2' else np.sum(r)
            best = max(best, v)
        return best
    # HYB/SPLIT: split u = u_L + u_H; bound each of the 4 bilinear pieces into the hybrid output, take max (sum norm inputs)
    k0 = p['k0'] if f == 'HYB' else KCTX['K'] - 1
    Kmax = max(Kmax, 3*k0 + 50); ks = np.arange(-Kmax, Kmax + 1)
    W = np.array([piece(f, p, k)[0] for k in ks])
    low = np.abs(ks) <= k0
    def r_of(k):
        j = ks; kj = k - j; m = np.abs(kj) <= Kmax
        return j[m], kj[m], W[k + Kmax]/(W[j[m] + Kmax]*W[kj[m] + Kmax])
    isL = lambda idx: np.abs(idx) <= k0
    def pieceC(inL, inR):
        """valid bounds (83 §2.3): low (l1) output slots and high (l2) output slots separately."""
        lo_sum, hi_max = 0.0, 0.0
        per_j = {}                       # for L x H -> low output: sup_j (sum_{k low} r(k,j)^2)^{1/2}
        for k in range(-min(Kmax, 2*k0 + 400), min(Kmax, 2*k0 + 400) + 1):
            j, kj, r = r_of(k)
            mm = (isL(j) if inL == 'L' else ~isL(j)) & (isL(kj) if inR == 'L' else ~isL(kj))
            if not mm.any(): continue
            rr = r[mm]; jj = j[mm]
            low_out = abs(k) <= k0
            if inL == 'L' and inR == 'L':
                c = rr.max()
                if low_out: lo_sum = max(lo_sum, c)      # l1 x l1 -> l1: sup r (submultiplicativity form)
                else: hi_max = max(hi_max, c)
            elif inL == 'H' and inR == 'H':
                if low_out: lo_sum += rr.max()           # Cauchy-Schwarz per output slot
                else: hi_max = max(hi_max, math.sqrt(np.sum(rr**2)))
            else:
                if low_out:
                    ja = jj if inL == 'L' else (k - jj)  # index of the l1 factor
                    for a, v in zip(ja, rr): per_j[a] = per_j.get(a, 0.0) + v*v
                else: hi_max = max(hi_max, rr.max())     # weighted Young l1 * l2 -> l2
        if per_j: lo_sum = max(lo_sum, math.sqrt(max(per_j.values())))
        return lo_sum + hi_max
    return max(pieceC(a, b) for a in 'LH' for b in 'LH')

# ------------------------------------------------------------------ e <- t (C_TA)
def CTA(f, p, K, Lam=LAM_P):
    ks = list(range(-K + 1, K)); c = [B.c0(k, Lam) for k in ks]
    return fwd_from_l2(f, p, ks, c)

# ------------------------------------------------------------------ e <- g (E_x) under the family, per-harmonic 78 row
_LS = {}
def LamS(k):
    k = int(round(k))
    if k not in _LS: _LS[k] = A.LamS_est(k)[0]
    return _LS[k]

_LR = {}
def LamR(k):
    k = int(round(k))
    if k not in _LR: _LR[k] = A.LamR_screened(k)
    return _LR[k]

def ex_k(k, g, P, alpha, cD):
    G, Gs, CU, Cosc, Gosc = P
    a0 = 1/math.sqrt(g['s0']*Om*k); a1 = min(1/math.sqrt(nu), 1/math.sqrt(g['lam']*g['s2']*Om*k)); a2 = g['a2']
    wk = k**alpha
    rhoR = math.sqrt(Om/g['s0'])*k**(0.5 - alpha) + (nu*cD*a2 + CU*a1 + G*a0)/wk
    tr = math.sqrt((4/A.R1)*a1**2 + 2*a1*(A.C_B*a2 + 2*A.ETA1*a1 + A.ETA2*a0))/wk
    return LamR(k)*rhoR + LamS(k)*nu*tr

def Ex_family(f, p, K, g, P, alpha, cD, kmax=2e5, npts=36):
    """|| e<-g : l2_k(|k|>=K) -> family ||, with per-harmonic e(k) on a geometric grid, monotone-sandwich (e decreasing,
    weight increasing) on each cell; l2-to-l1 part summed with both signs of k; power-law tail beyond kmax."""
    grid = np.unique(np.round(np.geomspace(K, kmax, npts)).astype(int))
    e = np.array([ex_k(k, g, P, alpha, cD) for k in grid])
    lp = piece(f, p, K)[1]
    sup, s2 = 0.0, 0.0
    for i in range(len(grid) - 1):
        wR = piece(f, p, grid[i + 1])[0]
        if lp == 1: s2 += 2*(grid[i + 1] - grid[i])*(wR*e[i])**2
        else: sup = max(sup, wR*e[i])
    # tail beyond kmax: fit slope of w e
    wl = np.array([piece(f, p, k)[0] for k in grid])
    sl = math.log(wl[-1]*e[-1]/(wl[-4]*e[-4]))/math.log(grid[-1]/grid[-4])
    if lp == 1:
        if 2*sl >= -1: return math.inf, sl
        s2 += 2*(wl[-1]*e[-1])**2*grid[-1]/(-(2*sl + 1))
        return math.sqrt(s2), sl
    if sl > 1e-3: return math.inf, sl
    return sup, sl

# ------------------------------------------------------------------ Perron roots
def perron(M): return max(abs(np.linalg.eigvals(np.asarray(M, float))))

PH = dict(z_ce=0.05, z_ec=0.05, c_GX=0.04, L_lg=0.1, eps_l=0.1, c_l=31.3, t_l=1.56, g_l=1.03)   # 78 placeholders / values

def M78(eps, A_c, A_t, A_g, C_TA, E_x, rc, fec):
    """78 §8.1 unified Z0 (rows/cols c,t,g,e,l); theta's are a diagonal similarity (Perron-invariant).
    Exterior-norm dependence: c<-e x rc, e<-c (z_ec + c_GammaXi) x fec."""
    c, t, g, e, l = range(5)
    M = np.zeros((5, 5))
    M[c, c] = eps*A_c; M[c, e] = PH['z_ce']*rc; M[c, l] = PH['c_l']
    M[t, c] = eps*A_t; M[t, l] = PH['t_l']
    M[g, c] = eps*A_g; M[g, l] = PH['g_l']
    M[e, c] = (PH['z_ec'] + PH['c_GX'])*fec; M[e, t] = C_TA; M[e, g] = E_x      # c_GammaXi = e<-c collar (64 row 15)
    M[l, g] = PH['L_lg']; M[l, l] = PH['eps_l']
    return M

def eps_star(A_c, A_t, A_g, C_TA, E_x, rc, fec):
    lo, hi = 0.0, 1.0
    if perron(M78(0, A_c, A_t, A_g, C_TA, E_x, rc, fec)) >= 1: return 0.0
    for _ in range(60):
        mid = math.sqrt(max(lo, 1e-14)*hi) if lo > 0 else hi/10
        if perron(M78(mid, A_c, A_t, A_g, C_TA, E_x, rc, fec)) < 1: lo = mid
        else: hi = mid
        if hi/max(lo, 1e-300) < 1.001: break
    return lo

def M79toy(C_TA, rc):
    return np.array([[0.0, 2.0, 0.1, 0.05*rc], [0.0, 0.5, 0.02, 0.0], [0.1, 0.5, 0.5, 0.0], [0.09, C_TA, 0.0, 0.0]])

# ------------------------------------------------------------------ main
if __name__ == '__main__':
    out = dict(families={}, design={})
    Ks = (130, 160, 200, 290, 340)
    fams = fam_list()
    print("83 extn_scan.py -- exterior norm candidates. FLOAT, INDICATIVE. Lambda_P = 6.025, rho = 1, Om = 0.42")

    print("\n[1] family constants: algebra C_alg (12 Lemma Q'), alpha_req, reverse r_c = ||ext -> core l1(1+|k|)|| and forward f_ec, K_c = K_E")
    for f, p in fams:
        KCTX['K'] = 290; nm = fname(f, p); d = dict(C_alg=algebra_const(f, p), alpha=alpha_req(f, p))
        for K in Ks:
            KCTX['K'] = K; d[f'rc_{K}'] = rev_to_core(f, p, K); d[f'fec_{K}'] = core_to_ext(f, p, K)
        KCTX['K'] = 290
        out['families'][nm] = d
        print(f"  {nm:22s} C_alg={d['C_alg']:.3f} alpha>= {d['alpha']:.2f}  r_c(K=130/200/290/340) = "
              + " / ".join(f"{d[f'rc_{K}']:.3g}" for K in (130, 200, 290, 340))
              + "   f_ec(290) = %.3g" % d['fec_290'], flush=True)

    print("\n[2] e<-t: C_TA = ||diag C_TA(k) : l2_k(|k|<K) -> family||  (79 route min(i,ii), Lambda_P = 6.025)")
    print("      per-k c0(k): " + ", ".join(f"k={k}:{B.c0(k, LAM_P):.2f}" for k in (0, 1, 4, 16, 64, 128, 256, 400)))
    for f, p in fams:
        nm = fname(f, p)
        for K in Ks:
            KCTX['K'] = K; out['families'][nm][f'CTA_{K}'] = CTA(f, p, K)
        print(f"  {nm:22s} " + "  ".join(f"K={K}: {out['families'][nm][f'CTA_{K}']:.4g}" for K in Ks), flush=True)
    print("  (79 toy 4x4 Perron at the l1 K=287 / l2 s=1 values, as a continuity check):",
          f"{perron(M79toy(CTA('L1', dict(beta=1.0), 287, 4.0), 1)):.3f} / {perron(M79toy(CTA('L2', dict(s=1.0), 287, 4.0), 1)):.3f} (Lambda = 4; REFEREE 1.59 / 0.971)")

    print("\n[3] E-hat design per (K, alpha) (78 a4b_ttail design, main row G12 mid) and e<-g under each family")
    P = A.MAIN[1]; sD = A.sigma_eff(P[0], P[2], 'DA'); cDA = A.cDelta('DA')
    alphas = [0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0]
    for K in (160, 200, 290, 340):
        LS = LamS(K); LRK = LamR(K)
        for al in alphas:
            I = dict(A.BASE); I['alpha'] = al; I['LamR_K'] = LRK; I['LamR_kmax'] = LRK*K
            resp = A.E_resp(K, P, sD, cDA, al)
            g, e = A.design(K, P, I, sD, cDA, resp, LRK, LS)
            key = f'K={K}|a={al}'
            if g is None:
                print(f"  {key}: no Ehat design with q <= 0.9 (K below K_E for the main row)"); out['design'][key] = None; continue
            Ex78 = A.Ex_row(K, g, P, al, cDA, LRK, LS)[0]
            rec = dict(q=g['q'], lam=g['lam'], a2=g['a2'], cinf=g['cinf'], A_c=e['A_c'], A_t=e['A_t'], A_g=e['A_g'], rho=e['rho'],
                       Ex_78=Ex78, Ex={})
            KCTX['K'] = K
            for f, p in fams:
                v, sl = Ex_family(f, p, K, g, P, al, cDA)
                rec['Ex'][fname(f, p)] = v
            out['design'][key] = rec
            print(f"  {key}: q={g['q']:.3f} lam={g['lam']:.2g} c_inf={g['cinf']:.3g} A_c={e['A_c']:.4g} A_t={e['A_t']:.4g} A_g={e['A_g']:.4g} "
                  f"rho^={e['rho']:.3g} E_x(78, single k=K, unweighted)={Ex78:.4g}", flush=True)
            print("        E_x per family: " + ", ".join(f"{n}={v:.3g}" for n, v in rec['Ex'].items()), flush=True)

    print("\n[4] Perron root of the 78-unified Z0 (c,t,g,e,l) and eps* (Perron = 1); A_c at kappa_Q^B = 1e3 as in 78 main row")
    print("    (per family: alpha = alpha_req rounded up to the design grid; K_E in {160, 200, 290, 340})")
    out['perron'] = {}
    for f, p in fams:
        nm = fname(f, p); fr = out['families'][nm]
        al = min(a for a in alphas if a >= fr['alpha'] - 1e-9) if fr['alpha'] <= max(alphas) else None
        row = []
        for K in (160, 200, 290, 340):
            rec = out['design'].get(f'K={K}|a={al}')
            if rec is None: row.append(f"K={K}: n/a"); continue
            if not math.isfinite(rec['A_g']):   # joint block rho^ >= 1 at this K (main row): borrow K=290 amplifications (ASSUMED)
                r290 = out['design'][f'K=290|a={al}']; rec = dict(rec, A_c=r290['A_c'], A_t=r290['A_t'], A_g=r290['A_g'])
            Ex = rec['Ex'][nm]; Ct = fr[f'CTA_{K}']
            if not math.isfinite(Ex): row.append(f"K={K}: E_x=inf"); continue
            args = (rec['A_c'], rec['A_t'], rec['A_g'], Ct, Ex, fr[f'rc_{K}'], fr[f'fec_{K}'])
            p6, p4 = perron(M78(1e-6, *args)), perron(M78(3e-4, *args))
            es = eps_star(*args)
            # 78's theta_e = 1 row-sum window (hard): eps < 1/(A_t C_TA) and eps < 1/(A_g E_x)
            ew = min(1/(rec['A_t']*Ct), 1/(rec['A_g']*Ex))
            out['perron'][f'{nm}|K={K}'] = dict(alpha=al, C_TA=Ct, E_x=Ex, rc=fr[f'rc_{K}'], fec=fr[f'fec_{K}'], perron_1e6=p6,
                                               perron_3e4=p4, eps_star=es, eps_window_theta_e1=ew, A_g=rec['A_g'], A_t=rec['A_t'])
            row.append(f"K={K}: C_TA={Ct:.3g} E_x={Ex:.3g} rho(1e-6)={p6:.3f} rho(3e-4)={p4:.3f} eps*={es:.2g} eps_win(te=1)={ew:.2g}")
        print(f"  {nm:22s} alpha={al}\n      " + "\n      ".join(row), flush=True)

    json.dump(out, open(os.path.join(HERE, 'extn_scan.json'), 'w'), indent=1, default=float)
    print("\nwrote extn_scan.json")

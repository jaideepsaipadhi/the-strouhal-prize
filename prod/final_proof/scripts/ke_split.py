#!/usr/bin/env python3
"""85 -- lowering K_E.  Float, INDICATIVE.  Needs ke_schrod.json (run ke_schrod.py first).
[A] mean-flow-relative split, ANALYTIC energy (Lemma 85-A): mean block by 59's energy form with (Cbar, Gbar, Gbar_s),
    oscillation by Neumann in |v|_k = max(||grad v||/y_k, ||v||/z_k): q_osc = Cosc*y + Gosc*z.  Compared with 59's full-U K_E.
[B] localized reaction (Lemma 85-B): 59's level-0 reaction charges  G_s z^2 (Re), G z^2 (Im) and level-2 G z x  are replaced by
    a nu y^2 + beta(a) z^2  (beta from ke_schrod.json), level-2 G z x by x (sqrt(a2 nu) y + sqrt(beta_2(a2)) z).
    Level-2 G y^2 terms and the weight commutator are kept as in 59 (conservative).
[C] per-harmonic mean-flow inverse + oscillatory Neumann (Lemma 85-C), resolvent from the Oseen symbol (lower proxy for the
    certified value) and from the analytic mean-flow energy bound (upper): onset K_low(q).
[D] cost with certinv2 (74) rates and the 57/68 coupled anchors, 71 GB cap.
usage: python3 ke_split.py > ke_split.log  (~3-6 min)"""
import numpy as np, json, os, sys, time
from scipy.optimize import minimize
nu, Om = 2/65, 0.42
H = os.path.dirname(os.path.abspath(__file__))
SJ = json.load(open(os.path.join(H, 'ke_schrod.json')))
AL = SJ['alphas']

def form(K, P, lam, s0, s2, alpha=0.5):
    """P: dict CU, Cosc, Gosc, G (sup, level-2 y^2 terms), Re0=(a,b), Im0=(a,b), L2zx=(a,b) or None (-> G)."""
    d = (1+25/K)**alpha - 1
    good = np.zeros(3); bad = np.zeros((3, 3)); G = P['G']
    aR, bR = P['Re0']; aI, bI = P['Im0']
    good[1] += nu*(1 - aR - s0*aI)
    bad[2, 2] += bR + d*P['Gosc']; bad[1, 2] += d*P['Cosc']
    good[2] += s0*Om*K
    bad[1, 2] += s0*(P['CU'] + d*P['Cosc']); bad[2, 2] += s0*(bI + d*P['Gosc'])
    good[0] += lam*nu
    if P.get('L2zx') is None: zx_y, zx_z = 0.0, G
    else: a2, b2 = P['L2zx']; zx_y, zx_z = np.sqrt(a2*nu), np.sqrt(b2)
    bad[1, 1] += lam*G; bad[0, 2] += lam*(zx_z + d*P['Gosc']); bad[0, 1] += lam*(d*P['Cosc'] + zx_y)
    good[1] += lam*s2*Om*K
    bad[0, 1] += lam*s2*(P['CU'] + d*P['Cosc'] + zx_y); bad[1, 1] += lam*s2*(2*P['CU'] + G)
    bad[0, 2] += lam*s2*(zx_z + d*P['Gosc'])
    l = np.array([lam*np.hypot(1, s2), 0.0, np.hypot(1, s0)])
    if good[1] <= 0: return None
    M = np.diag(good) - np.diag(np.diag(bad))
    for i, j in [(0, 1), (0, 2), (1, 2)]: M[i, j] -= bad[i, j]/2; M[j, i] -= bad[i, j]/2
    return M, good, l

def qv(F):
    if F is None: return 9.0
    M, g, _ = F; return 1 - np.linalg.eigvalsh(M/np.sqrt(np.outer(g, g)))[0]
gl, gs_ = np.logspace(-4, 0, 6), np.logspace(-2.5, 1, 9)
def best_q(K, P):
    bq, bp = 9, None
    for lam in gl:
        for s0 in gs_:
            for s2 in gs_:
                q = qv(form(K, P, lam, s0, s2))
                if q < bq: bq, bp = q, (lam, s0, s2)
    r = minimize(lambda p: qv(form(K, P, *np.exp(p))), np.log(bp), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-5, maxiter=300))
    return min(bq, r.fun)
def K_of(P, qt, lo=14, hi=3000):
    if best_q(hi, P) > qt: return None
    while hi - lo > 1:
        m = (lo+hi)//2
        if best_q(m, P) <= qt: hi = m
        else: lo = m
    return hi
def K_schrod(Pb, B, qt, Ktrial):
    """B: beta lists; screen absorption fractions (a_Re, a_Im, a_2) at K = Ktrial, bisect the best 3."""
    cands = []
    for iR in range(len(AL)):
        for iI in range(len(AL)):
            if AL[iR] + AL[iI] > 0.6: continue
            for i2 in range(1, len(AL)):
                P = dict(Pb, Re0=(AL[iR], B['gs'][iR]), Im0=(AL[iI], B['g'][iI]), L2zx=(AL[i2], B['g2'][i2]))
                cands.append((best_q(Ktrial, P), (AL[iR], AL[iI], AL[i2]), P))
    cands.sort(key=lambda c: c[0]); best, arg = None, None
    for q0, a, P in cands[:3]:
        K = K_of(P, qt, hi=best if best else 3000)
        if K is not None and (best is None or K < best): best, arg = K, a
    return best, arg

if __name__ == '__main__':
    t0 = time.time()
    print(f"nu={nu:.5f} Om={Om}  (85 ke_split.py; INDICATIVE)")
    for key, R in SJ['res'].items():
        if not key.startswith('R=30'): continue
        sup = R['sup']; G = max(R['g'][0], 1e-9); Gs = R['gs'][0]; Gb = R['gbar'][0]; Gbs = R['gbar_s'][0]
        Gosc = sup['O']
        print(f"\n=== model {key}: sup g={G:.2f} sup gs={Gs:.2f} sup gbar={Gb:.2f}  G_osc(sup)={Gosc:.2f}")
        for a, bg, bgs, b2 in zip(AL, R['g'], R['gs'], R['g2']):
            print(f"   a={a:.2f}: beta_g={bg:6.3f}  beta_gs={bgs:6.3f}  sqrt(beta_g2)={np.sqrt(max(b2,0)):6.3f}")
        for CU, Cosc in ((1.75, 0.25), (1.75, 0.5)):
            Pb = dict(CU=CU, Cosc=Cosc, Gosc=Gosc, G=G)
            P59 = dict(Pb, Re0=(0, Gs), Im0=(0, G), L2zx=None)
            k59 = [K_of(P59, q) for q in (0.5, 0.75)]
            kS = [K_schrod(Pb, R, q, max(20, int(0.6*k))) for q, k in zip((0.5, 0.75), k59)]
            print(f"  CU={CU} Cosc={Cosc}:  59-form K_E(1/2,3/4) = {k59}   |  85-B localized K_E(1/2,3/4) = {[k[0] for k in kS]}  (a_Re,a_Im,a_2 = {[k[1] for k in kS]})  [{time.time()-t0:.0f}s]", flush=True)
    # ---------------- [A] analytic mean-flow split vs full (level 0 closed form, 59 §2.1)
    print("\n[A] level-0 analytic: full c* = G + CU sqrt(Gs/nu)  vs  split: mean c̄* then Neumann q_osc = Cosc*y + Gosc*z")
    def lvl0_yz(K, C, Gf, Gsf):
        """min over s of Cosc*y + Gosc*z, (y, z) = level-0 bounds of the MEAN block per unit ||f|| (59 §2.1 with bars)."""
        best = np.inf
        for s in np.logspace(-3, 1, 400):
            m = s*Om*K - Gsf - s*Gf - s*s*C*C/(4*nu)
            if m <= 0: continue
            rho = np.hypot(1, s); z = rho/m
            a_ = s*Om*K - Gsf - s*Gf                       # nu y^2 - s C y z + a z^2 <= rho z  (ellipse); max of Cosc y + Gosc z on it
            zz = np.linspace(0, 1, 801)*rho/m
            disc = np.maximum((s*C*zz)**2 + 4*nu*(rho*zz - a_*zz*zz), 0)
            yy = (s*C*zz + np.sqrt(disc))/(2*nu)
            best = min(best, (Cosc_*yy + Gosc_*zz).max())
        return best
    for (G, Gs, Gbar, Gbars, CU, Cbar, Cosc_, Gosc_) in [(7.5, 4.3, 6.9, 3.9, 1.75, 1.6, 0.25, 1.5), (11.22, 11.22, 9.4, 9.4, 1.75, 1.6, 0.25, 5.61), (11.22, 11.22, 9.4, 9.4, 2.1, 1.85, 0.5, 5.61)]:
        cfull = G + CU*np.sqrt(Gs/nu); cbar = Gbar + Cbar*np.sqrt(Gbars/nu)
        Kf = [int(np.ceil(cfull/(q*Om))) for q in (0.5, 0.75)]
        Ks = []
        for q in (0.5, 0.75):
            K = 14
            while K < 5000 and lvl0_yz(K, Cbar, Gbar, Gbars) > q: K += 1
            Ks.append(K)
        print(f"  G={G} Gs={Gs} Gbar={Gbar} CU={CU} Cbar={Cbar} Cosc={Cosc_} Gosc={Gosc_}:  c*={cfull:.1f} c̄*={cbar:.1f}  full K0(1/2,3/4)={Kf}  split K0(1/2,3/4)={Ks}")
    # ---------------- [C] per-harmonic Oseen-symbol resolvent (L2 -> E_k), Neumann row sum
    print("\n[C] per-harmonic mean-flow inverse, Neumann q_k = rho_k (Cosc/sqrt(nu) + Gosc/sqrt(k Om)),  rho_k = ||R_k||_{L2->E_k}")
    def rho_sym(k, Cb):
        w = k*Om; xs = np.linspace(-3*w/Cb, 3*w/Cb, 4001)
        best = 0
        for x2 in np.linspace(0, 3*w/Cb, 301):
            xi2 = xs**2 + x2**2
            v = np.sqrt(w + nu*xi2)/np.hypot(w + Cb*xs, nu*xi2)
            best = max(best, v.max())
        return best
    ks = [2, 5, 10, 20, 30, 40, 50, 60, 80, 100, 130, 160, 200, 250, 300]
    for Cb in (1.0, 1.5):
        rs = [rho_sym(k, Cb) for k in ks]
        print(f"  Cbar={Cb}: rho_k: " + " ".join(f"{k}:{r:.3g}" for k, r in zip(ks, rs)))
        for Cosc, Gosc in ((0.25, 1.5), (0.5, 3.0), (0.25, 3.75), (0.5, 5.61)):
            qs = [r*(Cosc/np.sqrt(nu) + Gosc/np.sqrt(k*Om)) for k, r in zip(ks, rs)]
            def kq(qt):
                for k in range(2, 2000):
                    if rho_sym(k, Cb)*(Cosc/np.sqrt(nu) + Gosc/np.sqrt(k*Om)) <= qt: return k
            print(f"     Cosc={Cosc} Gosc={Gosc}: q_k " + " ".join(f"{k}:{q:.2f}" for k, q in zip(ks, qs)) + f"   K_low(1/2)={kq(0.5)} K_low(3/4)={kq(0.75)}", flush=True)
    print(f"done {time.time()-t0:.0f}s")

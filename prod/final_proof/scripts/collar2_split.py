#!/usr/bin/env python3
"""87 -- collar edges under 83's SPLIT exterior norm (s = alpha = 1, K_E = 290), with the two PROVED sharpenings of 87:
  (G) Lemma 87-G: route (ii) for E-hat -- the r = 100 single layer CANCELS (no Lambda_S term, no level-2 a2, no k Omega term);
  (T) Lemma 87-F: transport coefficient v-bar (not 2 v-bar) since U-bar - e1 and v are both divergence-free.
Also the harmonic-resolved exterior restructure (87 §4): e = e_lo (|k| <= K_lo, l1(1+|k|)) + e_hi (weighted l2), C_TA split.
FLOAT, INDICATIVE (kernel tables of 79 are float).  Run: python3 scripts/collar2_split.py > scripts/collar2_split.log  (~2-4 min)"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import a4b_ttail as A
import collar2_edges as CE
nu, Om = 2/65, 0.42
VB, GA, LAM_H = CE.VB, CE.GA, CE.LAM_H
KE = 290; KT = 289

def ex_ii(k, g, alpha, layer=False, LSK=None):
    """route (ii) e<-g at harmonic k per unit ||v||_g (a0, a1 at harmonic k as in 83 ex_k); optional 78-layer for comparison."""
    a0 = 1/math.sqrt(g['s0']*Om*k); a1 = min(1/math.sqrt(nu), 1/math.sqrt(g['lam']*g['s2']*Om*k))
    wk = k**alpha; L = CE.LR(k); Lc = CE.LC(k)
    d = dict(F=L*(VB*a1 + GA*a0), ramp=L*(a0 + 2*nu*a1 + nu*a0/98), circles=nu*Lc*(2**0.5 + 1)*a1, laplace=LAM_H*a0)
    if layer:
        a2 = g['a2']
        tr = math.sqrt((4/A.R1)*a1**2 + 2*a1*(A.C_B*a2 + 2*A.ETA1*a1 + A.ETA2*a0))
        d['layer'] = LSK*nu*tr
    return {kk: v/wk for kk, v in d.items()}

if __name__ == '__main__':
    print("87 collar2_split.py -- collar edges under SPLIT (s = alpha = 1, K_E = 290). FLOAT, IND.")
    P = A.MAIN[1]; sD = A.sigma_eff(P[0], P[2], 'DA'); cDA = A.cDelta('DA')
    LS = {int(k): v for k, v in json.load(open(os.path.join(HERE, 'collar2_LamS.json'))).items()}
    out = {}
    for al in (0.5, 0.75, 1.0):
        I = dict(A.BASE); I['alpha'] = al; LRK = A.LamR_screened(KE); I['LamR_K'] = LRK; I['LamR_kmax'] = LRK*KE
        resp = A.E_resp(KE, P, sD, cDA, al)
        g, e = A.design(KE, P, I, sD, cDA, resp, LRK, A.LamS_est(KE)[0])
        ks = np.unique(np.round(np.geomspace(KE, 2e5, 60)).astype(int))
        rows = []
        for k in ks:
            p = ex_ii(int(k), g, al); pl = ex_ii(int(k), g, al, layer=True, LSK=A.LamS_est(int(k))[0] if k not in LS else LS[k]['LamS'])
            rows.append((int(k), sum(p.values()), sum(pl.values()), p))
        wsplit = lambda k: (1 + k)**1.0                         # SPLIT s = 1 weight on |k| >= K_E
        # sup over k of weight*E(k): E decreasing, weight increasing -> sandwich on cells (use right weight, left E)
        sup_ii = max(wsplit(rows[i + 1][0])*rows[i][1] for i in range(len(rows) - 1))
        sup_l = max(wsplit(rows[i + 1][0])*rows[i][2] for i in range(len(rows) - 1))
        sl = math.log(rows[-1][1]*wsplit(rows[-1][0])/(rows[-5][1]*wsplit(rows[-5][0])))/math.log(rows[-1][0]/rows[-5][0])
        print(f"\n[alpha={al}] design q={g['q']:.3f} lam={g['lam']:.3g} s0={g['s0']:.3g} s2={g['s2']:.3g} Gam_E={g['Gam']:.3g} A_g={e['A_g']:.4g} A_t={e['A_t']:.4g}")
        for k, E, El, p in rows[::6]:
            print(f"   k={k:6d}: E_ii(k)={E:.4g} [" + ", ".join(f"{a} {b:.3g}" for a, b in p.items()) + f"]  with 78 layer {El:.4g}  | (1+k)E_ii={wsplit(k)*E:.4g}")
        print(f"   SPLIT e<-g = sup_k (1+k) E(k): route (ii), no layer = {sup_ii:.4g};  with the (cancelled) layer = {sup_l:.4g};  tail slope of (1+k)E_ii: {sl:.3f}")
        out[f'alpha={al}'] = dict(sup_ii=sup_ii, sup_layer=sup_l, Gam=g['Gam'], A_g=e['A_g'], A_t=e['A_t'], slope=sl,
                                  prod_Ag=sup_ii*e['A_g'])
    # ---------------------------------------------------------- e<-t under SPLIT and the harmonic-resolved restructure
    print("\n[C_TA] per-harmonic route (ii), transport coefficient v-bar (Lemma 87-F); Lambda_P = 6.025")
    ks = np.arange(0, KT + 1)
    C = np.array([CE.CTA(int(k), cv=1) for k in ks])
    def l2l1(K1, K2, w=lambda k: 1 + k):      # || diag C : l2 -> l1(w) || over K1 <= |k| <= K2, both signs
        idx = (ks >= K1) & (ks <= K2); v = (w(ks[idx])*C[idx])**2
        mult = np.where(ks[idx] == 0, 1, 2)
        return math.sqrt((mult*v).sum())
    full = l2l1(0, KT)
    print(f"   per-harmonic sup {C.max():.2f} (k=0);  SPLIT (l1(1+|k|) on |k|<K_E): {full:.4g}")
    res = {}
    for Klo in (0, 5, 13, 26, 51):
        lo = l2l1(0, Klo)
        hi1 = max(((1 + ks[Klo + 1:])*C[Klo + 1:]).max(), 0) if Klo < KT else 0
        hi34 = (((1 + Klo)**0.25)*((1 + ks[Klo + 1:])**0.75)*C[Klo + 1:]).max()
        hi0 = C[Klo + 1:].max()
        res[Klo] = dict(lo=lo, hi_s1=hi1, hi_s34=hi34, hi_s0=hi0)
        print(f"   K_lo={Klo:3d}: e_lo slot (l2->l1(1+|k|), |k|<=K_lo) = {lo:8.2f} | e_hi slot per-harmonic sup, weight (1+|k|)^s: s=1 {hi1:7.1f}, s=3/4 (cont.) {hi34:6.1f}, s=0 {hi0:5.2f}")
    out['CTA'] = dict(per_harm=float(C.max()), split=full, resolved=res)
    json.dump(out, open(os.path.join(HERE, 'collar2_split.json'), 'w'), indent=1, default=float)

def graph_row(kgrid=(290, 400, 600, 1000, 2000, 5000), al=1.0):
    """own energy-norm slot (Lemma 87-N): E-hat column normed by ||w P L v||; per-harmonic exterior weight (1+k)."""
    P = A.MAIN[1]; sD = A.sigma_eff(P[0], P[2], 'DA'); cDA = A.cDelta('DA'); res = {}
    for k in kgrid:
        r = A.E_resp(k, P, sD, cDA, al); wk = k**al; L = CE.LR(k); Lc = CE.LC(k)
        E = (L*(VB*r['y'] + GA*r['z']) + L*(r['z'] + 2*nu*r['y'] + nu*r['z']/98) + nu*Lc*(2**0.5 + 1)*r['y'] + LAM_H*r['z'])/wk
        res[k] = dict(y=r['y'], z=r['z'], E=E, wE=(1 + k)*E)
        print(f"   k={k:5d}: y={r['y']:.4g} z={r['z']:.4g} E_graph(k)={E:.4g}  (1+k)E={(1 + k)*E:.3f}", flush=True)
    return res

def cta0_subcollar():
    """k = 0 route (ii) with the ramp terms on A = [98,99] only (collar2_ramp.json Lambda_R(98-99) = 182.8), cv = 1."""
    RP = json.load(open(os.path.join(HERE, 'collar2_ramp.json'))); LA = RP['98-99']['LamR0']; LS_ = RP['98-100']['LamR0']; L = CE.LAM
    t = dict(laplace=LAM_H/L**2, u_d1chi=LA/L**2, grad_chi=LA*2*nu/L, u_over_r=LA*nu/(98*L**2), F_transport=LS_*VB/L,
             F_react=LS_*GA/L**2, circles=nu*CE.LC(0)*(2**0.5 + 1)/L)
    return t

if __name__ == '__main__':
    print("\n[graph] own energy-norm slot for E-hat, alpha = 1, SPLIT weight (1+k)")
    gr = graph_row()
    t = cta0_subcollar()
    print("\n[C_TA(0) sub-collar] " + ", ".join(f"{a} {b:.2f}" for a, b in t.items()) + f"  total {sum(t.values()):.2f}")
    o = json.load(open(os.path.join(HERE, 'collar2_split.json'))); o['graph'] = gr; o['CTA0_sub'] = sum(t.values())
    json.dump(o, open(os.path.join(HERE, 'collar2_split.json'), 'w'), indent=1, default=float)

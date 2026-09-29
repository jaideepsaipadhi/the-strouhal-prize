#!/usr/bin/env python3
"""83 extn_final.py -- final numbers for the chosen exterior norm (SPLIT, s = alpha = 1). FLOAT, INDICATIVE except
§A (exact rational check of the 3/2 algebra bound). Reads extn_scan.json (run extn_scan.py first). < 1 min.
Usage: python3 scripts/extn_final.py > scripts/extn_final.log"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import extn_scan as S
J = json.load(open(os.path.join(HERE, 'extn_scan.json')))

print("[A] SPLIT(s=1) algebra: brute-force bilinear piece constants vs the proved 3/2 (83 Lemma A)")
for K in (5, 26, 130, 290):
    S.KCTX['K'] = K
    c = S.algebra_const('SPLIT', dict(s=1.0), Kmax=3*K + 60)
    print(f"  K={K}: numeric C_alg = {c:.4f}  (proved bound 1.5; H*H piece 1 + 2*sqrt(2/K) = {1 + 2*math.sqrt(2/K):.3f})")

print("\n[B] Lip-row harmonic factors (79 §3.2): W_K = (sum_{|l|<K}(1+|l|)^2)^{1/2}; (J,t),(c,t) ~ W_K, (t,t) ~ W_K^2")
W = lambda K: math.sqrt(sum((1 + abs(l))**2 for l in range(-K + 1, K)))
Jt100, tt100 = 1.22e5, 2.31e7        # 79 R4 at K = 100 (l1(1+|k|) low range = SPLIT low range)
Jt100_l2, tt100_l2 = 1.39e4, 2.81e6  # 79 R6, weighted l2 s = 1
for K in (130, 200, 290, 340):
    f = W(K)/W(100)
    # l2(s=1) sup-type factors scale like K (sup (1+k)) and K^2 respectively
    g = K/100
    print(f"  K={K}: W_K={W(K):.4g}  SPLIT (J,t)+(c,t) {Jt100*f:.3g}/th_T  (t,t) {tt100*f*f:.3g}/th_T^2   |  L2(s=1) {Jt100_l2*g:.3g} / {tt100_l2*g*g:.3g}")

print("\n[C] Perron root of the 78 unified Z0 vs the placeholder z_ce (the only exterior->core edge), eps = 1e-6, K = 290")
P = J['perron']
for nm in ('SPLIT(s=1)', 'SPLIT(s=0.75)', 'L2(s=1)', 'L2(s=0.75)', 'L1(beta=1)'):
    r = P.get(f'{nm}|K=290')
    if not r: continue
    row = []
    for z in (0.01, 0.05, 0.1, 0.2):
        S.PH['z_ce'] = z
        row.append(f"z_ce={z}: {S.perron(S.M78(1e-6, 0, r['A_t'], r['A_g'], r['C_TA'], r['E_x'], r['rc'], r['fec'])):.3f}")
    print(f"  {nm:15s} " + "  ".join(row))
S.PH['z_ce'] = 0.05
print("  (A_c term set to 0 above: row c is eps*A_c = 2.3e-3 at eps = 1e-6, immaterial)")

print("\n[D] chosen norm, per K_E (78 design at alpha = 1; K = 160/200 borrow K = 290 amplifications, no E-hat with q<=0.9 there)")
fam = J['families']['SPLIT(s=1)']
for K in (130, 160, 200, 290, 340):
    r = P.get(f'SPLIT(s=1)|K={K}')
    if r is None:
        print(f"  K={K}: C_TA={fam[f'CTA_{K}']:.4g}  r_c={fam[f'rc_{K}']:.3g}  E-hat design not run / not available -> Perron n/a"); continue
    print(f"  K={K}: C_TA={r['C_TA']:.4g} E_x={r['E_x']:.4g} A_t={r['A_t']:.4g} A_g={r['A_g']:.4g} r_c={r['rc']:.3g} f_ec={r['fec']:.3g} "
          f"Perron(1e-6)={r['perron_1e6']:.3f} Perron(3e-4)={r['perron_3e4']:.3f} eps*={r['eps_star']:.2g}")

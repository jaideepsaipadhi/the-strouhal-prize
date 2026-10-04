#!/usr/bin/env python3
"""143: rigorous (arb) sizing of the local piece S_W of Lemma 143-L on layout L80f.
V+ = C^2 piecewise (P_q + triharmonic kernel T_m) on a SUB-MESH S refining each layout element into n_e equal pieces;
then V+^{perp a} = (+)_s W_s with W_s inside the full bubble space of sub-element s (Lemma 143-L(b)), so for every mode m
   sup_{W} sum_e w_e b2_e / a <= max_s w_e / Lam_s^2,  sup_W sum_e w0_e b0_e / a <= max_s w0_e / Lam_s^4,
   Lam_s = 1/(h_s sqrt(lam5 (rho_s+1)/(rho_s-1)))   (61 P1/P2 with p = 5 = ALL bubbles, weight rho+s in [rho-1, rho+1]).
lam5 = certified unweighted all-bubble constant from poinc_bubble.certify(5, None) (exact fmpq + arb Gershgorin).
Given eps (S2/S0 budgets for the target weights), choose the least n_e; report certified S_W for the target
weights (t^2, t^4) and for the Q weights (G_sym, (2 G_sym)^2), and dim V+ per mode (q_s = max(p_e, qmin)).
Also the rigorous angular alternative (71-T1 on one clamped sub-element, m >= 4): kappa2 <= ((m-1)/(m-3)) (b_s/m)^2.
Run: python3 scripts/tc_submesh.py [eps2] [eps0] [qmin]   (< 1 min).  RIGOROUS (arb) for S_W; dims are bookkeeping."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, fmpq, ctx
ctx.prec = 128
from poinc_bubble import certify
from tailsplit_layout_defs import lay
from tailsplit_core import tgt
eps2 = arb(sys.argv[1]) if len(sys.argv) > 1 else arb('0.05')
eps0 = arb(sys.argv[2]) if len(sys.argv) > 2 else arb('0.05')
qmin = int(sys.argv[3]) if len(sys.argv) > 3 else 8
nu = arb(2)/65
def Gs(b): return arb('5.5') if b <= 1.5 else arb('2.5') if b <= 4 else arb('0.6') if b <= 30 else arb('0.07')
def A(x):   # exact decimal -> arb
    s = repr(x)
    if '.' in s: i, f = s.split('.'); return arb(fmpq(int(i+f), 10**len(f)))
    return arb(int(x))
r5 = certify(5, None); assert r5['certified']
n_, d_ = map(int, r5['lam_q'].split('/')); lam5 = arb(n_)/d_
print(f"# all-bubble unweighted constant (p=5): lam5 <= {r5['lam_q']} = {float(lam5.mid()):.6e}  (C = 1/sqrt(lam5) = {float((1/lam5.sqrt()).mid()):.4f}) certified={r5['certified']}")
E, P, M = lay("L80f")
tot = dict(S2=arb(0), S0=arb(0), SGs=arb(0), SGf=arb(0)); nsub = []; dimV = 0
print(" e  [a, b]            t_e     n_e   h_s       Lam_s(min)   w2/Lam^2   w0/Lam^4   q_s")
for e in range(len(P)):
    a, b = A(E[e]), A(E[e+1]); t = arb(repr(tgt((E[e]+E[e+1])/2))); w2, w0 = t*t, t**4
    G = Gs(E[e+1]); ws, wf = G, 4*G*G
    n = 1
    while True:
        h = (b - a)/(2*n); worst = arb(0)
        for j in range(n):               # sub-element j: centre c, rho = c/h (smallest rho binds: j = 0)
            pass
        c0 = a + h; rho = c0/h
        lam = lam5*(rho + 1)/(rho - 1); Lam = 1/(h*lam.sqrt())
        if bool(w2/Lam**2 <= eps2) and bool(w0/Lam**4 <= eps0): break
        n += 1
    q = max(P[e], qmin); nsub.append(n); dimV += n*(q + 1 + 6) - 3*n
    for key, w, pw in (("S2", w2, 2), ("S0", w0, 4), ("SGs", ws, 2), ("SGf", wf, 4)):
        tot[key] = max(tot[key], w/Lam**pw)
    print(f"{e+1:2d} [{E[e]:>7},{E[e+1]:>7}] {float(t.mid()):7.2f} {n:5d} {float(h.mid()):.3e}  {float(Lam.mid()):9.2f}  {float((w2/Lam**2).mid()):.3e}  {float((w0/Lam**4).mid()):.3e}  {q}")
QW = (tot['SGs'] + tot['SGf'].sqrt())/nu
print(f"# certified S_W (all m): S2 <= {tot['S2'].str(5)}  S0 <= {tot['S0'].str(5)}  SGs <= {tot['SGs'].str(5)}  SGf <= {tot['SGf'].str(5)}")
print(f"# Q-contribution bound (SGs_W + sqrt(SGf_W))/nu <= {QW.str(5)}  (additive inside Q_m = (SGs_V+SGs_W + sqrt(SGf_V+SGf_W))/nu)")
print(f"# sub-elements: {sum(nsub)} (per element {nsub});  dim V+ per mode ~ {dimV}")
json.dump(dict(eps2=float(eps2.mid()), eps0=float(eps0.mid()), nsub=nsub, dimV=dimV, lam5=r5['lam_q'],
               SW={k: float(v.upper()) for k, v in tot.items()}, QW=float(QW.upper())),
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"tc_submesh_{float(eps2.mid())}.json"), "w"), indent=1)

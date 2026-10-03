#!/usr/bin/env python3
"""354: loop-Neumann lemma numbers (354_LOOP_NEUMANN.md).  Pure float => IND.  usage (from scripts/): python3 a354/ln354.py
(1) G = C_sg*exp(2 eps0 C_sg ||M||)  (Gronwall/Dyson factor replacing Theorem A's worst-case gain n0 = 5.26)
(2) N_win := int ||f|| dtau / D_w(f) for the envelope of the O16 source, D_w = sup over unit tau-windows of L2-in-tau
    profiles: x-bar source ||S(tau)|| ~ x^p e^{-2 g (x-R0)} (320: rate 2gR0-1/2) and loop source ~ x^p W^-1 e^{-g(x-R0)} (one x-bar factor)
(3) tau_eff = G*N_win*P/5.26 ; Z1 from 352's z1() (budget 0.1327)."""
import os, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
src = open(os.path.join(SC, 'a352', 'o17norm352.py')).read().split('cases = [')[0]
ns = {'__file__': os.path.join(SC, 'a352', 'o17norm352.py')}; exec(src, ns); z1, SWF, BUD = ns['z1'], ns['SWF'], ns['BUD']
Csg, eps0, M = 1.000617, 0.155, 1.625e-2; G = Csg*math.exp(2*eps0*Csg*M)
R0, g, p = 300.0, 3.962e-3, 0.5
def nwin(rate_fn, T=12.0, n=240001):
    t = np.linspace(0, T, n); f = rate_fn(t); dt = t[1]-t[0]
    L1 = np.trapezoid(f, t); c = np.concatenate([[0], np.cumsum((f[1:]**2+f[:-1]**2)/2*dt)]); w = int(round(1/dt))
    return L1/math.sqrt(max(c[w:]-c[:-w])), L1
xb = lambda t: np.exp(p*t - 2*g*R0*(np.exp(t)-1))
lp = lambda t: np.exp((p-0.25)*t - g*R0*(np.exp(t)-1))
nx, _ = nwin(xb); nl, _ = nwin(lp)
out = [f"== 354 loop-Neumann ; budget {BUD:.4f} ; G = {G:.5f} (C_sg {Csg}, eps0 {eps0}, ||M|| {M}) =="]
out.append(f"N_win x-bar source (rate 2g) = {nx:.3f} ; N_win loop source (rate g, W^-1) = {nl:.3f}")
out.append(f"{'case':52s} {'tau_eff':>8s} {'Z1 K1n480':>10s} {'Z1 K3n320':>10s}")
cases = [('coherent direct (352: 0.018/5.92 x 5.26 -> ratio)', 0.018/5.92),
         ('lemma, x-bar-type window, P=1', G*nx/5.26), ('lemma, loop window, P=1', G*nl/5.26),
         ('lemma, loop window, P=2', 2*G*nl/5.26), ('lemma, loop window, P=3', 3*G*nl/5.26),
         ('lemma, loop window, P=10 (modulus/exact)', 10*G*nl/5.26), ('lemma, loop window, P=1, G=1.50 (e0*Lambda_w 0.204 reading)', 1.50*nl/5.26),
         ('lemma, loop window, P=2, G=1.50', 3.0*nl/5.26),
         ('crude: loop window x 1/(1-0.888) (no Gronwall)', nl/5.26/0.112),
         ('346 status quo', 1.0), ('rigorous chain incl. loop (352)', 3.36)]
for name, tau in cases:
    a = z1(tau, SWF, 0.0983)[0]; b = z1(tau, SWF, 0.216)[0]
    out.append(f"{name:52s} {tau:8.3f} {a:9.4f}{'*' if a>=BUD else ' '} {b:9.4f}{'*' if b>=BUD else ' '}")
lo, hi = 0.0, 6.0
for _ in range(60):
    m = (lo+hi)/2; lo, hi = (m, hi) if z1(m, SWF, 0.0983)[0] < BUD else (lo, m)
out.append(f"break-even tau_eff {lo:.3f} => max admissible phase factor P* = {lo*5.26/(G*nl):.2f} (loop window)  ; * = FAIL ; IND")
txt = "\n".join(out); print(txt); open(os.path.join(HERE, 'ln354.log'), 'w').write(txt+"\n")

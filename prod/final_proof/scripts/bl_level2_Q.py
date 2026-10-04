"""81 §2.3: arb re-evaluation of the 71 tail sizing with (i) the extended P1 table (bl_poinc_ext_*.json + poinc_bubble.json),
(ii) the ring-variable angular cut of REFEREE N71-2: wall run [1,1.5] uses modes > M_w = 263 (c = 263/261), elsewhere modes > M = 603
(c = 603/601), and (iii) the corrected constant Lambda_theta = (M+1)/(b sqrt(c_M)) (< M/b; N71-1).  Layouts: A = 61 layout with
p = 70/72 on [4,28]; B = [4,28] split into h=2 elements at p = 36.  G_sym, G_full = 2 G_sym are the 54 ASSUMED values."""
import json
from flint import arb, ctx
ctx.prec = 256
nu = arb(2)/65; t1 = arb('0.188'); Lw = arb('175.3')
J = []
for f in ('poinc_bubble.json', 'bl_poinc_ext_i.json', 'bl_poinc_ext_i2.json', 'bl_poinc_ext_ii.json'):
    d = json.load(open(f)); J += d['elements'] if isinstance(d, dict) else d
assert all(d['certified'] for d in J)
def lam_r(a, b, p):
    for d in J:
        if abs(d['a']-a) < 1e-9 and abs(d['b']-b) < 1e-9 and d['p'] == p:
            n_, d_ = map(int, d['lam_q'].split('/')); return 1/(arb(d['h'])*(arb(n_)/d_).sqrt())
    raise KeyError((a, b, p))
def Gs(b): return 5.5 if b <= 1.5 else 2.5 if b <= 4 else 0.6 if b <= 30 else 0.07
def c(M): return arb(M)/(M-2)
Mw, M = 263, 603
def run(name, els):
    a_s = arb(0); rf = arb(0); ok = True
    print(f"--- layout {name} ---")
    for (a, b, p) in els:
        G = arb(Gs(b)); Gf = 2*G; lr = lam_r(a, b, p)
        L = Lw if b == 1.5 else ((G*3)/(nu*t1)).sqrt()
        # angular: classes present on this element (wall: modes 264..603 with c(263) AND modes >=604 with c(603))
        cls = [(Mw, c(Mw))] if b == 1.5 else []
        cls.append((M, c(M)))
        angS = min(arb(m+1)/(cm.sqrt()*b) for m, cm in cls)                 # Lambda_theta (G_sym term)
        angF = min((arb(m)*(m+1)/cm.sqrt()).sqrt()/b for m, cm in cls)      # G_full term
        e_ok = bool(lr >= L and angS >= L and angF >= L); ok &= e_ok
        for m, cm in cls:
            a_s = max(a_s, G/lr**2, cm*G*b*b/arb(m+1)**2); rf = max(rf, Gf/lr**2, cm.sqrt()*Gf*b*b/(arb(m)*(m+1)))
        print(f" [{a:5.1f},{b:5.1f}] p={p:3d} target {float(L.mid()):7.3f}  Lr {float(lr.mid()):8.3f}  Lth {float(angS.mid()):8.3f}  LthF {float(angF.mid()):8.3f}  {'ok' if e_ok else 'FAIL'}")
    Q = (a_s + rf)/nu
    print(f" Q = {Q.str(10)}  (<= 0.188: {bool(Q <= t1)}; all elements ok: {ok})")
base = [(1, 1.5, 48), (1.5, 2.5, 24), (2.5, 4, 32)]
far = [(a, a+8, 32) for a in range(28, 100, 8)]
for p in (70, 72):
    run(f"A (h=4, p={p} on [4,28])", base + [(a, a+8, p) for a in (4, 12, 20)] + far)
run("B (h=2 split, p=36 on [4,28])", base + [(a, a+4, 36) for a in range(4, 28, 4)] + far)
print("N71-1 check: (M+1)/sqrt(c_M) vs M:", [(m, str((arb(m+1)/c(m).sqrt()).str(9))) for m in (Mw, M)])
print("wall run, global-M alternative (M_w raised to 603): Lambda_theta,w =", (arb(604)/(c(603).sqrt()*arb(1.5))).str(8), " (the withdrawn '402')")

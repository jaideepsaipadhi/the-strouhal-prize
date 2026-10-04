"""k259.py -- doc 259: k-uniform cover of the tight N_U (arb259 joint Galerkin) on top of k244's cU cover.
sup_{k>=K'} N_U <= max over cover cells [k, 1.01k] (k >= K') of  T0(cU_cell) + TUtiny(x_a) + EU(x_a),
T0 monotone in cU (PSD); T0(c) evaluated from ONE certified lam_G(c_ref) by the rank-one Weyl step lam_G(c) <= lam_G(c_ref) + (c - c_ref)_+ V1^2.
usage: LAY=ext CUT=5 NB=40 ND=40 python3 k259.py [c_ref]"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('NG', '8')
import arb244 as A, k244 as KC, arb259 as T
from flint import arb, ctx
ctx.prec = 4*max(T.NB, T.ND) + 256
qs = T.outpolys(); GD = T.gram_data(qs); tB, tD = T.tails()
Cf = KC.cfree_L(); cref = arb(sys.argv[1]) if len(sys.argv) > 1 else Cf
t0 = time.time(); gam, lf, rel = T.lam_joint(GD, qs, cref); cc, nr = T.cross(qs, cref)
V1sq = A.V1**2
def T0of(c):
    g = gam + max(arb(0), arb((c - cref).upper()))*V1sq
    return ((g + tD**2)/2 + (((g - tD**2)/2)**2 + cc*cc).sqrt()).sqrt() + tB
def rest(x):
    C = KC.consts(x); al = 2*A.nu*x*x; sq = (2*A.nu*al).sqrt()
    ydout = C['ak']*C['SUP0'] + C['SUP']/A.r1
    TUt = A.V1*A.Uf*(ydout + C['SUP']/A.r1)*((A.R*A.R - A.r1*A.r1)/2).sqrt()
    EU = A.Uf*(2*A.CA + A.nu*((2*A.CC2 + A.CLP) + A.CDL*A.PSIW)/sq)
    return TUt + EU
print(f"# k259 LAY={A.LAY} CUT={A.CUT} NB={T.NB} ND={T.ND} Cfree_L={float(Cf.mid()):.5f} cref={float(cref.mid()):.5f} lamG(cref)^1/2={float(gam.sqrt().upper()):.5f} c={float(cc.upper()):.4f} [{time.time()-t0:.1f}s]", flush=True)
cells = []; k = 120.0; KBIG = 3e4
while k < KBIG:
    kb = min(k*1.01, KBIG); xa, xb = KC.xofk(k), KC.xofk(kb)
    Bx, _ = KC.Bcover(xa, xb); cU = Cf + Bx
    v = T0of(cU) + rest(xa); cells.append((k, kb, arb(v.upper()), float(cU.upper()))); k = kb
xB = KC.xofk(KBIG); C = KC.consts(xB); G = max(A.up(w) for a, b, w in A.clip(A.gcells, 'Gfull', 1.0, float(A.r1.mid())))
Bcr = G**2*(4*(C['Mp'] + C['M'])/xB**3 + C['Mp']**2*(1/(4*xB**3) + 3/(8*xB**4)) + C['M']**2/(4*xB**3))
vbig = arb((T0of(Cf + Bcr) + rest(xB)).upper())
print(f"  max cover cU = {max(c for a, b, v, c in cells):.5f} (cref {float(cref.mid()):.5f}: Weyl step used iff larger)")
sfx = lambda K2: max([v for a, b, v, c in cells if b > K2] + [vbig])
print(f"  first cells: " + ', '.join(f"[{a:.1f},{b:.1f}] {float(v.upper()):.4f} cU={c:.4f}" for a, b, v, c in cells[:3]) + f"; k>=3e4 {float(vbig.upper()):.4f}")
print("  NU sup_(k>=K'): " + ' '.join(f"{K2}:{float(sfx(K2).upper()):.4f}" for K2 in (120, 125, 130, 134, 135, 140, 143, 145, 150, 155, 160, 200, 1000, 10000)), flush=True)

"""89 (2): arb re-evaluation of the 71/81 tail sizing Q on 80 §3.4's 28-element layout, with the certified P1 values of
p1_layout28.json (exact lam_q) and ONE angular class M = 603 on every element (80: no M-jumps; 81's class W / M_w = 263
withdrawn per REFEREE 80-81).  Lambda_theta = (M+1)/(b sqrt(c_M)), G_full term sqrt(M(M+1)/sqrt(c_M))/b, c_M = M/(M-2).
G_sym by zone (54 ASSUMED values, as bl_level2_Q.py), G_full = 2 G_sym.  Q = (a_s + rf)/nu, target 0.188."""
import json
from flint import arb, fmpq, ctx
ctx.prec = 256
nu = arb(2)/65; t1 = arb('0.188'); Lw = arb('175.3'); M = 603
J = json.load(open(__file__.rsplit('/', 1)[0] + '/p1_layout28.json'))
assert all(d['certified'] for d in J) and len(J) == 28
def A(s):
    if '.' in s: i, f = s.split('.'); return arb(fmpq(int(i+f), 10**len(f)))
    return arb(int(s))
def Gs(b): return 5.5 if b <= 1.5 else 2.5 if b <= 4 else 0.6 if b <= 30 else 0.07
c = arb(M)/(M-2)
a_s = arb(0); rf = arb(0); ok = True; rows = []
print(" e  [a, b]              p   target    Lr        Lth       LthF     radial term  angular term  ok")
for d in J:
    a, b = A(d['a']), A(d['b']); bf = float(d['b']); h = (b - a)/2
    n_, d_ = map(int, d['lam_q'].split('/')); lr = 1/(h*(arb(n_)/d_).sqrt())
    G = arb(Gs(bf)); Gf = 2*G
    L = Lw if bf <= 1.5 else ((G*3)/(nu*t1)).sqrt()
    angS = arb(M+1)/(c.sqrt()*b); angF = (arb(M)*(M+1)/c.sqrt()).sqrt()/b
    e_ok = bool(lr >= L and angS >= L and angF >= L); ok &= e_ok
    rad = G/lr**2 + Gf/lr**2; ang = c*G*b*b/arb(M+1)**2 + c.sqrt()*Gf*b*b/(arb(M)*(M+1))
    a_s = max(a_s, G/lr**2, c*G*b*b/arb(M+1)**2); rf = max(rf, Gf/lr**2, c.sqrt()*Gf*b*b/(arb(M)*(M+1)))
    print(f"{d['e']:2d} [{d['a']:>8},{d['b']:>8}] {d['p']:3d} {float(L.mid()):8.3f} {float(lr.mid()):9.3f} {float(angS.mid()):9.3f} {float(angF.mid()):9.3f}  {float((rad/nu).mid()):.3e}  {float((ang/nu).mid()):.3e}  {'ok' if e_ok else 'FAIL'}")
Q = (a_s + rf)/nu
print(f"Q = {Q.str(12)}   Q <= 0.188: {bool(Q <= t1)}   margin 0.188/Q - 1 = {float(((t1/Q)-1).mid())*100:.4f}%   all elements ok: {ok}")
# largest radial-only contribution (what p controls)
qr = max((arb(Gs(float(d['b'])))*3/(1/((A(d['b'])-A(d['a']))/2*(arb(int(d['lam_q'].split('/')[0]))/int(d['lam_q'].split('/')[1])).sqrt()))**2) for d in J)/nu
print(f"max radial (G_sym + G_full)/(nu Lr^2) = {qr.str(8)}  (vs the angular binder; p could be LOWERED only if this stays below Q)")

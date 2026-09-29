"""144: Q of 89 (p1_doc80.py formula, arb) with the 54-ASSUMED zone G replaced by the certified per-element
(G_sym,e, G_full,e) of gs_sup.py (measured G_full, not 2 G_sym).  Lambda_r from p1_doc80.json (certified P1).
Also: the lever table (smallest global M making Q <= 0.188, and Q with a safety factor s on G).
Usage: python3 gs_Q.py gs_sup_A.json [gs_sup_B.json ...] [safety=1.0]"""
import sys, json
from flint import arb, fmpq, ctx
ctx.prec = 256
d0 = __file__.rsplit('/', 1)[0]
js = [a for a in sys.argv[1:] if a.endswith('.json')]; sf = [a for a in sys.argv[1:] if not a.endswith('.json')]
S = arb(sf[0]) if sf else arb(1)
Gd = {}
for f in js:                      # several certified runs: every value is a valid upper bound -> take the min per element
    J = json.load(open(f)); lo = min(c['r0'] for c in J['cells']); hi = max(c['r1'] for c in J['cells'])
    for g in J['elements']:
        if not (lo <= g['a'] + 1e-12 and hi >= g['b'] - 1e-12): continue    # partial run: element not fully covered
        o = Gd.setdefault(g['e'], dict(g)); o['Gsym'] = min(o['Gsym'], g['Gsym']); o['Gfull'] = min(o['Gfull'], g['Gfull'])
G = [Gd[e] for e in sorted(Gd)]
P = json.load(open(d0 + '/p1_doc80.json'))
nu = arb(2)/65; t1 = arb('0.188')
def q(s): return fmpq(*map(int, s.split('/'))) if '/' in s else fmpq(int(s))
def Q(M, verbose=False, s=S):
    c = arb(M)/(M-2); a_s = arb(0); rf = arb(0); rows = []
    for d, g in zip(P, G):
        assert d['e'] == g['e']
        a, b = arb(q(d['a'])), arb(q(d['b'])); h = (b-a)/2
        n_, d_ = map(int, d['lam_q'].split('/')); lr = 1/(h*(arb(n_)/d_).sqrt())
        Gs = s*arb(g['Gsym']); Gf = s*arb(g['Gfull'])
        tS = max(Gs/lr**2, c*Gs*b*b/arb(M+1)**2); tF = max(Gf/lr**2, c.sqrt()*Gf*b*b/(arb(M)*(M+1)))
        a_s = max(a_s, tS); rf = max(rf, tF); rows.append((d['e'], g['Gsym'], g['Gfull'], (tS+tF)/nu))
    Qv = (a_s + rf)/nu
    if verbose:
        for e, gs, gf, qe in rows: print(f"  e{e:02d} G_sym {gs:.5f} G_full {gf:.5f}  Q_e {float(qe.mid()):.4e}")
    return Qv
Qv = Q(603, True)
print(f"safety {S}: Q(M=603) = {Qv.str(12)}  <= 0.188: {bool(Qv <= t1)}  margin {float((t1/Qv-1).mid())*100:.3f}%")
for M in (263, 300, 400, 500, 603):
    print(f"  M={M}: Q = {Q(M).str(8)}")

# Tail r >= R = 1e4: sup W^2|grad E| <= Frobenius( sup W^2|g_c| + sup W^2|l_c| ) componentwise.
import pickle, sympy as sp, math
from flint import arb, ctx
from arbeval import compile_expr
from cE_bb import iv, sqrtpos
ctx.prec = 80
R = 1e4; TM = 1/math.sqrt(R); A = arb(65)/4; TH = arb(0.5, 0.5)
G = pickle.load(open('tail_g.pkl', 'rb')); o = pickle.load(open('kern_sym2.pkl', 'rb'))
Gf = [compile_expr(e, None) for e in G]
# ---- g-part, w in [0, Wb]: branch and bound in (tau, w); tau in [0, TM]
Wb = 7.0
def gbox(t0, t1, w0, w1):
    tau = iv(t0, t1); w = iv(w0, w1); sg = w*tau/(2*A).sqrt()
    env = dict(tau=tau, w=w, q=(-(w*w)).exp(), rp=sqrtpos(1 - sg*sg), th0=TH, th1=TH)
    return [abs(f(env)).upper() for f in Gf]
gsup = [0.0]*6; stack = [(0.0, TM, k*0.05, (k+1)*0.05) for k in range(int(Wb/0.05))]; n = 0
while stack:
    b = stack.pop(); n += 1; v = gbox(*b)
    # accept a box if its enclosure width is small relative to the running maxima, else split in w then tau
    if max(float(x) for x in v) <= 1.02*max(max(gsup), 1e-3) or (b[3]-b[2]) < 1e-3:
        gsup = [max(g, float(x)) for g, x in zip(gsup, v)]; continue
    t0, t1, w0, w1 = b; wm = (w0+w1)/2
    if (w1 - w0) > 1e-3: stack += [(t0, t1, w0, wm), (t0, t1, wm, w1)]
    else: gsup = [max(g, float(x)) for g, x in zip(gsup, v)]
print("g-part, w<=%.1f: boxes %d, sup per component %s" % (Wb, n, ["%.4f" % g for g in gsup]))
# ---- g-part, w >= Wb: monomial bound, each monomial is c * tau^p * w^k * q * (rp^j, th^i factors <= 1)
tau, w, q = sp.symbols('tau w q', positive=True)
for i, e in enumerate(G):
    tot = arb(0)
    for t in sp.Add.make_args(e):
        d = t.as_powers_dict(); k = int(d.get(w, 0)); p = int(d.get(tau, 0)); assert d.get(q, 0) == 1 and p >= 0
        c = t.subs({tau: 1, w: 1, q: 1, sp.Symbol('rp', positive=True): 1, sp.Symbol('th0', positive=True): 1, sp.Symbol('th1', positive=True): 1})
        assert Wb**2 >= k/2
        tot += abs(compile_expr(c, None)({}))*arb(TM)**p*arb(Wb)**k*arb(-Wb*Wb).exp()
    gsup[i] = max(gsup[i], float(tot.upper()))
print("g-part incl. w>=Wb tail (<= e^-49 terms):", ["%.4f" % g for g in gsup])
# ---- l-part over the whole tail: W^2 l in (t = 1/r, sigma), polynomial
r, sig = sp.symbols('r sigma', positive=True); sn = sp.Symbol('sn', real=True); t = sp.Symbol('t', positive=True)
Lf = [compile_expr(sp.expand(sp.expand(e.subs(r, 1/t))*(1 + 1/t)*(1 + 2*sig**2/t)), None) for e in o['l']]
lsup = [0.0]*6
for j in range(400):
    s0, s1 = j/400, (j+1)/400; sg = iv(s0, s1); env = dict(t=iv(0, 1/R), sigma=sg, sn=2*sg*sqrtpos(1 - sg*sg))
    lsup = [max(l, float(abs(f(env)).upper())) for l, f in zip(lsup, Lf)]
print("l-part sup per component:", ["%.4f" % l for l in lsup])
tot = math.sqrt(sum(wt*(g + l)**2 for g, l, wt in zip(gsup, lsup, (1, 2, 1, 1, 2, 1))))
print("TAIL r >= %g: sup W^2|grad E|_F <= %.4f" % (R, tot))

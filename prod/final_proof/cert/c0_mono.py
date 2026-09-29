# Rigorous crude bound of nu r |grad E|_F on 0 < r <= RS: sum of |monomials| with sup bounds of each symbol.
import pickle, sympy as sp, math, sys
from flint import arb, ctx
ctx.prec = 100
RS = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
A = arb(65)/4; G = arb.const_euler(); xs = A*arb(RS)
ex = pickle.load(open('kern_small.pkl', 'rb'))
# sup bounds on (0, RS]  (proofs: 07 section 9)
R0max = xs.bessel_k(0) + (xs/2).log() + G                        # R0 increasing, R0(0+) = 0
P1s = xs*xs.bessel_k(1)                                           # P1 decreasing in (P1(xs), 1]
# |V| = a|P1 - 1|/x ; |P1-1| <= min(x^2 ln(1+4/x), 1 - P1(xs)) ; x ln(1+4/x) increasing in x
Vmax = A*min(xs*(1 + 4/xs).log(), (1 - P1s)/arb(1e-300) if False else xs*(1 + 4/xs).log())
Umax = A*((xs.exp() - 1)/xs)                                      # |U| <= a phi(a r), phi increasing
# |M| = r|ln(a r/2) + gamma| : on (0, RS] bounded by max(|m(RS)|, max_{r} |m(r)| at r* = 2 e^{-1-gamma}/a)
rstar = 2*(-1 - G).exp()/A
Mmax = max(abs(arb(RS)*((A*RS/2).log() + G)).upper(), abs(rstar*((A*rstar/2).log() + G)).upper())
sup = dict(r=arb(RS), sigma=arb(1), sn=arb(1), R0=abs(R0max), V=Vmax, U=Umax, M=arb(Mmax))
print({k: float(v.upper()) for k, v in sup.items()})
comp = []
for e in ex:
    tot = arb(0)
    for t in sp.Add.make_args(e):
        c, rest = t.as_coeff_Mul(); val = abs(arb(sp.Rational(c).p)/arb(sp.Rational(c).q)) if c.is_Rational else None
        if val is None: raise SystemExit("non-rational coeff %s" % c)
        for b, ex_ in rest.as_powers_dict().items():
            if b is sp.pi: val *= arb.pi()**int(ex_); continue
            val *= sup[b.name]**int(ex_)
        tot += val
    comp.append(tot)
fro = arb(sum(c.upper()**2*w for c, w in zip(comp, (1, 2, 1, 1, 2, 1)))).sqrt()
print("components:", ["%.3f" % float(c.upper()) for c in comp])
print("RIGOROUS: sup_{0<r<=%g} nu r |grad E|_F <= %.4f" % (RS, float(fro.upper())))

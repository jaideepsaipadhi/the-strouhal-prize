import sympy as sp
from flint import arb
def compile_expr(e, syms):
    """Return f(env)->arb evaluating sympy expr e with exact rationals; env maps symbol name -> arb."""
    def ev(t, env):
        if t.is_Symbol: return env[t.name]
        if t.is_Integer: return arb(int(t))
        if t.is_Rational: return arb(int(t.p))/arb(int(t.q))
        if t is sp.pi: return arb.pi()
        if t.is_Add:
            s = arb(0)
            for u in t.args: s += ev(u, env)
            return s
        if t.is_Mul:
            p = arb(1)
            for u in t.args: p *= ev(u, env)
            return p
        if t.is_Pow:
            b, x = t.args
            if x == sp.Rational(1, 2):
                v = ev(b, env)
                if v.lower() > 0: return v.sqrt()
                h = arb(v.upper()).sqrt(); h = h + arb(0, 1)*arb(h.rad())
                return h/2 + arb(0, 1)*(h/2)
            if x == sp.Rational(-1, 2): return 1/ev(b, env).sqrt()
            if x.is_Integer:
                bb = ev(b, env); n = int(x)
                return bb**n if n >= 0 else 1/(bb**(-n))
            if x.is_Rational: return ev(b, env)**(arb(int(x.p))/arb(int(x.q)))
        raise ValueError("unsupported %s" % t)
    return lambda env: ev(e, env)

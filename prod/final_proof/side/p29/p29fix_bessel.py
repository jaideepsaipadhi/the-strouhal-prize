#!/usr/bin/env python3
# p29fix_bessel.py -- drop-in wrapper for int_inv_arb.py (same CLI: OS/N/D ...), see 95_P29_FIX.md.
# CAUSE of the p29 blow-ups: arb's acb bessel_k (scaled and unscaled) returns uninformative enclosures
# ([+/- 1e13..1e98]) for |z| ~ 60-230 at the Oseen phase arg(kappa) ~ 0.47, INDEPENDENT of ctx.prec (80..1024 tested);
# its algorithm switch leaves a dead zone.  Not dependency / chunk width / pole issues.
# FIX: for |z| >= ZA use the Hankel expansion with the rigorous remainder of DLMF 10.40.10 (|ph z| <= pi/2):
#   K_n(z) = sqrt(pi/2z) e^{-z} [ sum_{j<l} a_j(n) z^{-j} + R_l ],
#   |R_l| <= 2 chi(l) exp(|n^2-1/4|/|z|) |a_l(n)| |z|^{-l},  chi(l) = sqrt(pi) Gamma(l/2+1)/Gamma(l/2+1/2),
#   a_j(n) = prod_{i=1..j} (4n^2-(2i-1)^2) / (j! 8^j).
# Evaluated directly on the input ball (no cancellation: terms decay), so Kball needs no derivative bound there.
import os, sys, math
sys.path.insert(0, os.getcwd())
import int_inv_arb as M
from flint import arb, acb, ctx
# v27 (REFEREE 95 (a),(b); 147 §4): every float taken from an arb ball is an OUTWARD-rounded upper bound
# (float(x.upper()) rounds to nearest -> one nextafter step up), and run_OS prints UPPER bounds (repr, 17 digits,
# round-trip exact) instead of 5-digit midpoints.  The log carries the marker line P29FIX_UPPER=v27 that
# p29fix_merge.py requires.
ZA = float(os.environ.get("FIX_ZA", "20")); NTERM = int(os.environ.get("FIX_L", "24"))
def fup(x):
    """float >= every point of the real ball x (outward: nearest rounding of .upper() may undershoot 1 ulp)."""
    v = float(arb(x).upper())
    assert math.isfinite(v), ("non-finite upper", x)
    return math.nextafter(v, math.inf)
def _up_str(x):
    return repr(fup(x))
def _patch_run_OS():
    import inspect
    src = inspect.getsource(M.run_OS)
    old = "(v[0].str(5, radius=False), v[1].str(5, radius=False))"
    assert src.count(old) == 1, "int_inv_arb.run_OS print line changed; re-audit p29fix"
    src = src.replace(old, "(_up_str(v[0]), _up_str(v[1]))")
    M._up_str = _up_str
    exec(compile(src, M.__file__, "exec"), M.__dict__)
_origBK = M.BK
def a_coef(n, j):
    v = arb(1)
    for i in range(1, j+1): v = v*(4*n*n-(2*i-1)**2)/(8*i)
    return v
def K_asym(n, z):
    z = acb(z); az = abs(z); azl = arb(az.lower())
    assert z.real > 0                                  # v28: certified (arb), not float(lower)
    s = acb(0); zp = acb(1)
    for j in range(NTERM):
        s += a_coef(n, j)*zp; zp = zp/z
    l = NTERM
    chi = arb.pi().sqrt()*arb(l/2+1).gamma()/arb(l/2+0.5).gamma()
    rem = 2*chi*(abs(arb(n*n)-arb(1)/4)/azl).exp()*abs(a_coef(n, l))/azl**l
    e = fup(rem)
    s = s + acb(arb(0, e), arb(0, e))
    return (arb.pi()/(2*z)).sqrt()*(-z).exp()*s
def BK(n, z):
    old = ctx.prec; ctx.prec = max(old, 128)
    try:
        zz = acb(z)
        if abs(zz) >= arb(ZA):                         # v28: certified region test (no 1-ulp admit)
            v = K_asym(n, zz)
            if not isinstance(z, acb): v = v.real
        else:
            v = _origBK(n, z)
    finally: ctx.prec = old
    assert v.is_finite(), ("BK not finite", n, z); return v
def Kball(n, zc, R):
    if abs(acb(zc)) - arb(R) >= arb(ZA):              # v28: certified; evaluate on the whole disc directly
        e = fup(R)
        v = BK(n, zc + acb(arb(0, e), arb(0, e)))
        assert float(abs(v).upper()) < 1e3, ("Kball loose", n, zc, R, v)
        return v
    return M._origKball(n, zc, R)
M._origKball = M.Kball
M.BK = BK; M.Kball = Kball
_patch_run_OS()
if "OS_PREC" in os.environ: ctx.prec = int(os.environ["OS_PREC"])
if os.environ.get("FIX_SELFTEST"):
    ctx.prec = 200
    for n in (0, 1):
        for z in (acb(25, 3), acb(40, 20), acb(18.79*3, 9.44*3)):   # compare with arb where arb is sharp
            ref = z.bessel_k(n); got = K_asym(n, z)
            print(n, z.str(4), ref.str(8), got.str(8), "overlap", ref.overlaps(got))
            assert ref.overlaps(got)
    # v28: region tests are certified: a ball straddling ZA must NOT take the Hankel branch
    _hit = []; _o = K_asym
    globals()['K_asym'] = lambda n, z: (_hit.append(1), _o(n, z))[1]
    BK(0, acb(arb(ZA, 1e-12), 0)); assert not _hit, 'straddling ball took the Hankel branch'
    BK(0, acb(ZA + 1, 0)); assert _hit, 'Hankel branch not taken above ZA'
    globals()['K_asym'] = _o
    # v27: outward rounding + upper-bound print
    x = arb(1) / 3
    assert fup(x) >= float(x.mid()) and arb(fup(x)) >= x and fup(arb(0)) > 0
    big = arb(2, 0.5)                                     # radius large: upper (2.5) must be printed, not mid (2)
    assert float(_up_str(big)) >= 2.5 and float(_up_str(big)) < 2.5 * (1 + 1e-8)
    def _names(co):
        out = set(co.co_names)
        for c in co.co_consts:
            if hasattr(c, "co_names"): out |= _names(c)
        return out
    assert "_up_str" in _names(M.run_OS.__code__), "run_OS not patched"
    print("p29fix selftest: Hankel overlaps + certified region test + fup outward + upper print OK")
    sys.exit(0)
print("P29FIX_UPPER=v27", flush=True)
m = sys.argv[1]
if m == "N": M.run_N(float(sys.argv[2]) if len(sys.argv) > 2 else 0.42)
elif m == "OS": M.run_OS(float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]))
elif m == "D": M.run_D(int(sys.argv[2]), int(sys.argv[3]))

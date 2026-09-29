cd /workspace/p29
cat > p29fix_bessel.py <<'P29EOF'
#!/usr/bin/env python3
# p29fix_bessel.py -- drop-in wrapper for int_inv_arb.py (same CLI: OS/N/D ...), see 95_P29_FIX.md.
# CAUSE of the p29 blow-ups: arb's acb bessel_k (scaled and unscaled) returns uninformative enclosures
# ([+/- 1e13..1e98]) for |z| ~ 60-150 at the Oseen phase arg(kappa) ~ 0.47, INDEPENDENT of ctx.prec (80..1024 tested);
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
ZA = float(os.environ.get("FIX_ZA", "20")); NTERM = int(os.environ.get("FIX_L", "24"))
_origBK = M.BK
def a_coef(n, j):
    v = arb(1)
    for i in range(1, j+1): v = v*(4*n*n-(2*i-1)**2)/(8*i)
    return v
def K_asym(n, z):
    z = acb(z); az = abs(z); azl = arb(az.lower())
    assert float(z.real.lower()) > 0
    s = acb(0); zp = acb(1)
    for j in range(NTERM):
        s += a_coef(n, j)*zp; zp = zp/z
    l = NTERM
    chi = arb.pi().sqrt()*arb(l/2+1).gamma()/arb(l/2+0.5).gamma()
    rem = 2*chi*(abs(arb(n*n)-arb(1)/4)/azl).exp()*abs(a_coef(n, l))/azl**l
    e = float(arb(rem).upper())
    s = s + acb(arb(0, e), arb(0, e))
    return (arb.pi()/(2*z)).sqrt()*(-z).exp()*s
def BK(n, z):
    old = ctx.prec; ctx.prec = max(old, 128)
    try:
        zz = acb(z)
        if float(abs(zz).lower()) >= ZA:
            v = K_asym(n, zz)
            if not isinstance(z, acb): v = v.real
        else:
            v = _origBK(n, z)
    finally: ctx.prec = old
    assert v.is_finite(), ("BK not finite", n, z); return v
def Kball(n, zc, R):
    if float((abs(zc) - R).lower()) >= ZA:          # evaluate on the whole disc directly
        e = float(arb(R).upper())
        v = BK(n, zc + acb(arb(0, e), arb(0, e)))
        assert float(abs(v).upper()) < 1e3, ("Kball loose", n, zc, R, v)
        return v
    return M._origKball(n, zc, R)
M._origKball = M.Kball
M.BK = BK; M.Kball = Kball
if "OS_PREC" in os.environ: ctx.prec = int(os.environ["OS_PREC"])
if os.environ.get("FIX_SELFTEST"):
    ctx.prec = 200
    for n in (0, 1):
        for z in (acb(25, 3), acb(40, 20), acb(18.79*3, 9.44*3)):   # compare with arb where arb is sharp
            ref = z.bessel_k(n); got = K_asym(n, z)
            print(n, z.str(4), ref.str(8), got.str(8), "overlap", ref.overlaps(got))
    sys.exit(0)
m = sys.argv[1]
if m == "N": M.run_N(float(sys.argv[2]) if len(sys.argv) > 2 else 0.42)
elif m == "OS": M.run_OS(float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]))
elif m == "D": M.run_D(int(sys.argv[2]), int(sys.argv[3]))
P29EOF
cat > p29fix_diag.py <<'P29EOF'
#!/usr/bin/env python3
# p29fix_diag.py -- list bad OS chunks of a pod run and write a rerun job list using p29fix_bessel.py.  See 95_P29_FIX.md.
#   python3 p29fix_diag.py JOBS LOGDIR NEWLOGDIR [THR]   (run from the dir holding int_inv_arb.py)
# bad = log missing / no '^OS ' line / nan|inf / any printed value > THR (default 1e3; genuine masses are O(1)).
import sys, re, os
jobs, logdir, newdir = sys.argv[1:4]; THR = float(sys.argv[4]) if len(sys.argv) > 4 else 1e3
FIX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "p29fix_bessel.py")
bad, out = 0, []
for line in open(jobs):
    m = re.search(r"int_inv_arb\.py\s+(OS\s+[^>]*?)\s*>\s*(\S+)", line)
    if not m: continue
    args, log = m.group(1), m.group(2)
    env = " ".join(t for t in line.split("python3")[0].split() if "=" in t)
    why = None
    if not os.path.exists(log): why = "missing"
    else:
        L = [l for l in open(log) if l.startswith("OS ")]
        if not L: why = "no OS line: " + (open(log).read().strip().splitlines() or [""])[-1][:90]
        else:
            s = L[-1]; nums = [float(x) for x in re.findall(r"'([-+0-9.eE]+|nan|inf)'", s.split(":", 1)[1].replace("'nan'", "'nan'"))]
            if re.search(r"nan|inf'", s.split("L=")[1]) or not nums or max(nums) > THR or any(x != x for x in nums): why = "values " + s.split(":", 2)[-1].strip()[:90]
    if why:
        bad += 1; nl = os.path.join(newdir, os.path.basename(log))
        print(f"BAD {log}: {args} | {why}")
        out.append(f"{env} python3 -u {FIX} {args} > {nl} 2>&1")
os.makedirs(newdir, exist_ok=True)
open(os.path.join(newdir, "rerun_jobs.txt"), "w").write("\n".join(out) + ("\n" if out else ""))
print(f"{bad} bad chunks -> {os.path.join(newdir, 'rerun_jobs.txt')}")
P29EOF
cat > p29fix_merge.py <<'P29EOF'
#!/usr/bin/env python3
# p29fix_merge.py -- merge OS chunk logs (later LOGDIRs override same-named logs), check each (Om,k,L) family covers
# [0 (rho0), L] contiguously with exactly one rho_hi=inf chunk (which adds the tail from L), and print the certified sums.
#   python3 p29fix_merge.py LOGDIR [LOGDIR2 ...]     values: sum of chunks x (1+1e-4) (5-significant-digit print rounding).
import sys, re, os, glob, math
logs = {}
for d in sys.argv[1:]:
    for f in glob.glob(os.path.join(d, "*.log")): logs[os.path.basename(f)] = f
fam = {}
pat = re.compile(r"^OS Om=(\S+) k=(\d+) rho\[([^,]+),([^\]]+)\] L=(\S+): (.*)$")
for b, f in sorted(logs.items()):
    for l in open(f):
        m = pat.match(l.strip())
        if not m: continue
        Om, k, lo, hi, L, d = m.groups(); d = eval(d)
        fam.setdefault((Om, int(k), L.rstrip(":")), []).append((float(lo), float(hi), d, b))
ok_all = True
for key in sorted(fam):
    ch = sorted(fam[key]); Om, k, L = key; Lf = float(L); probs = []
    if ch[0][0] > 1e-3: probs.append(f"starts at {ch[0][0]} (partial family)")
    for a, b2 in zip(ch[:-1], ch[1:]):
        if abs(a[1] - b2[0]) > 1e-9: probs.append(f"gap/overlap {a[1]}|{b2[0]} ({a[3]},{b2[3]})")
    infs = [c for c in ch if math.isinf(c[1])]
    if len(infs) != 1: probs.append(f"{len(infs)} inf chunks")
    elif infs[0] is not ch[-1]: probs.append("inf chunk not last")
    elif not infs[0][0] < Lf: probs.append(f"inf chunk starts at {infs[0][0]} >= L")
    for c in ch[:-1]:
        if c[1] > Lf + 1e-9: probs.append(f"chunk {c[3]} ends {c[1]} > L (tail would double count)")
    S = {nm: [0.0, 0.0] for nm in ("1", "W", "W2")}; bad = False
    for c in ch:
        for nm in S:
            for i in (0, 1):
                v = float(c[2][nm][i]); bad |= not (v == v and v < 1e3); S[nm][i] += v*(1+1e-4)
    if bad: probs.append("non-finite/huge chunk value")
    st = "OK" if not probs else "FAIL: " + "; ".join(probs); ok_all &= not probs
    print(f"Om={Om} k={k} L={L} chunks={len(ch)} tail-from-L={'yes' if len(infs)==1 and infs[0][0] < Lf else 'NO'} {st}")
    print("   " + "  ".join(f"{nm}: mass<={S[nm][0]:.5g} grad<={S[nm][1]:.5g}" for nm in S))
print("ALL FAMILIES OK" if ok_all else "SOME FAMILIES FAIL (partial families such as o26_outer, L=4 from 2.8, are expected to report 'starts at')")
P29EOF

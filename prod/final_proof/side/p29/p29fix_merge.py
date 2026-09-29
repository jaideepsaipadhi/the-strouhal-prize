#!/usr/bin/env python3
# p29fix_merge.py -- merge OS chunk logs (later LOGDIRs override same-named logs), check each (Om,k,L) family covers
# [0 (rho0), L] contiguously with exactly one rho_hi=inf chunk (which adds the tail from L), and print the certified sums.
#   python3 p29fix_merge.py LOGDIR [LOGDIR2 ...] [--allow-mid]
# v27: chunk values are OUTWARD-rounded upper bounds printed by p29fix_bessel.py (marker line P29FIX_UPPER=v27);
# a log without the marker printed midpoints (REFEREE 95 (b)) and FAILS its family unless --allow-mid (then the
# family is labelled MIDPOINT, not certified).  Sums: float sums of positive uppers x (1+1e-4) (covers the float
# summation rounding, <= n u relative).
import sys, re, os, glob, math
ALLOW_MID = "--allow-mid" in sys.argv
logs = {}
for d in [a for a in sys.argv[1:] if a != "--allow-mid"]:
    for f in glob.glob(os.path.join(d, "*.log")): logs[os.path.basename(f)] = f
fam = {}
pat = re.compile(r"^OS Om=(\S+) k=(\d+) rho\[([^,]+),([^\]]+)\] L=(\S+): (.*)$")
upper = {b: "P29FIX_UPPER=v27" in open(f).read() for b, f in logs.items()}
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
    # v28: int_inv_arb.run_OS integrates only up to top = min(rho_hi, L) and the inf chunk adds the tail from L
    # (independent of its rho_lo). So chunks extending past L are clipped at L (no double count) and chunks with
    # rho_lo >= L must contribute exactly 0 -- checked below instead of refusing the family.
    for c in ch:
        if c[0] >= Lf - 1e-12 and not math.isinf(c[1]):
            if any(float(c[2][nm][i]) > 1e-300 for nm in ("1", "W", "W2") for i in (0, 1)):
                probs.append(f"chunk {c[3]} starts at {c[0]} >= L but has nonzero area (clipping assumption violated)")
    S = {nm: [0.0, 0.0] for nm in ("1", "W", "W2")}; bad = False
    for c in ch:
        for nm in S:
            for i in (0, 1):
                v = float(c[2][nm][i]); bad |= not (v == v and v < 1e3); S[nm][i] += v*(1+1e-4)
    if bad: probs.append("non-finite/huge chunk value")
    mids = [c[3] for c in ch if not upper[c[3]]]
    if mids and not ALLOW_MID: probs.append(f"{len(mids)} midpoint-printed chunk(s) (no P29FIX_UPPER marker): {mids[:3]}")
    elif mids: probs.append("MIDPOINT (not certified; --allow-mid)")
    st = "OK" if not probs else "FAIL: " + "; ".join(probs); ok_all &= not probs
    print(f"Om={Om} k={k} L={L} chunks={len(ch)} tail-from-L={'yes' if len(infs)==1 else 'NO'} {st}")
    print("   " + "  ".join(f"{nm}: mass<={S[nm][0]:.5g} grad<={S[nm][1]:.5g}" for nm in S))
print("ALL FAMILIES OK" if ok_all else "SOME FAMILIES FAIL (partial families such as o26_outer, L=4 from 2.8, are expected to report 'starts at')")

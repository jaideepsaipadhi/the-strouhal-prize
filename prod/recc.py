"""Re_c TO CONVERGENCE IN (Nr, Nt, R_n). LINEAR EIGENVALUE WORK ONLY.

WHY THIS OUTRANKS EVERYTHING. The prize's domain is the TRUE infinite exterior domain
Omega = {x^2+y^2 > 1} with u -> (1,0) at infinity, so Re_c is ONE NUMBER. Ours reads 26.90 at R_n = 8
and ~53.5 at R_n = 32, against a literature value (Jackson 1987, the prize's own ref [7]) of ~46.
*** THAT SPREAD IS DISCRETISATION ERROR, WHICH MEANS Re_c, c = 2.1415e-02, sigma', ||q_u||_X AND THE
ITEM-8 CONSTANTS ARE ALL PROPERTIES OF AN OPERATOR THAT IS NOT THE PRIZE'S PDE. *** Nothing
quantitative in the ledger describes the right problem until this converges.

DESIGN, AND THE FLAW IT FIXES. The obvious sweep -- vary R_n at fixed (Nr,Nt) -- CONFOUNDS domain and
resolution, because h = ln(R_n)/Nr then changes by 2x across R_n = 8..64. So:
   SWEEP A (DOMAIN, h HELD FIXED):  R_n = 8, 16, 32, 64 with Nr scaled as Nr = Nr0 ln(R_n)/ln(8),
                                    Nt fixed. Isolates the truncation error.
   SWEEP B (RESOLUTION, R_n FIXED): at R_n = 32, vary Nr and Nt about the sweep-A point.
                                    Isolates the discretisation error.
A must converge in R_n and B must be flat. If B's spread is comparable to A's, A's numbers are
resolution artefacts and NOTHING is converged -- the run says so rather than hiding it.

MODE SELECTION IS EIGENVECTOR CONTINUATION THROUGHOUT (§65). Any fallback to St proximity gives the
spurious sigma = -0.1333 branch; that bug made landau.py silently wrong for two months.

THE QUESTION THIS ANSWERS: what is Re_c for the actual problem? If it lands at ~46-47 (below the
prize's window) then dRe ~ 3.3 is genuinely required and the amplitude problem is real. If it lands
>= 50 the amplitude problem disappears -- but §78 established that reading needs the TRUE value, not a
truncated one, so only the converged limit counts.
"""
import os, sys, math, numpy as np
import steadyom, hopfom

AM = float(os.environ.get('CAM', '0.75'))


def mode_at(Nr, Nt, Rn, Re, prev=None, itmax=8, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        st = abs(new-le); le = le + relax*(new-le)
        if st < tol: break
    return le, vec


def find_Rec(Nr, Nt, Rn, guess, tag, half=7.0):
    lo, hi = max(guess-half, 6.0), guess+half
    prev = None
    slo, prev = mode_at(Nr, Nt, Rn, lo, prev)
    shi, prev = mode_at(Nr, Nt, Rn, hi, prev)
    n = 0
    while slo.real*shi.real > 0 and n < 3:
        n += 1
        if slo.real > 0:
            lo = max(lo - 14.0, 5.0); slo, prev = mode_at(Nr, Nt, Rn, lo, prev)
        else:
            hi = hi + 18.0; shi, prev = mode_at(Nr, Nt, Rn, hi, prev)
    if slo.real*shi.real > 0:
        print("   %-30s NO BRACKET  s(%.1f)=%+.5f s(%.1f)=%+.5f" % (tag, lo, slo.real, hi, shi.real), flush=True)
        return None, None
    x0, y0, x1, y1 = lo, slo.real, hi, shi.real; le = shi
    for it in range(6):
        xm = x1 - y1*(x1-x0)/(y1-y0)
        le, prev = mode_at(Nr, Nt, Rn, xm, prev); ym = le.real
        x0, y0, x1, y1 = x1, y1, xm, ym
        if abs(ym) < 5e-9: break
    print("   %-30s Re_c = %9.4f   Om_c = %.6f   St = %.5f   |s| = %.1e"
          % (tag, x1, le.imag, le.imag/np.pi, abs(y1)), flush=True)
    return x1, le.imag


NR0, NT0, RN0 = 32, 24, 8.0
print("=== Re_c CONVERGENCE  (amap = %.2f) ===" % AM, flush=True)
print("SWEEP A -- DOMAIN with h = ln(R_n)/Nr HELD FIXED (Nt = %d):" % NT0, flush=True)
A = []; g = 27.0
for Rn in (8.0, 16.0, 32.0, 64.0):
    Nr = int(round(NR0*math.log(Rn)/math.log(RN0)))
    rc, omc = find_Rec(Nr, NT0, Rn, g, "R_n=%5.1f Nr=%3d h=%.4f" % (Rn, Nr, math.log(Rn)/Nr))
    if rc is None: break
    A.append((Rn, Nr, rc, omc)); g = rc; sys.stdout.flush()

print("\nSWEEP B -- RESOLUTION at R_n = 32 (sweep-A point was Nr=53, Nt=24):", flush=True)
B = []; g = next((c for (r, _, c, _) in A if r == 32.0), 50.0)
for (nr, nt) in ((40, 24), (53, 20), (53, 32), (66, 24)):
    rc, omc = find_Rec(nr, nt, 32.0, g, "Nr=%3d Nt=%3d" % (nr, nt))
    if rc is not None:
        B.append((nr, nt, rc, omc)); sys.stdout.flush()

print("\n=== VERDICT ===", flush=True)
if len(A) >= 2:
    print("   DOMAIN : " + " | ".join("R_n=%.0f -> %.3f" % (r, c) for r, _, c, _ in A), flush=True)
    if len(A) >= 3:
        d2 = A[-2][2]-A[-3][2]; d1 = A[-1][2]-A[-2][2]
        print("   increments %+.4f then %+.4f -> ratio %.3f  (|ratio| < 1 = converging)"
              % (d2, d1, abs(d1/d2) if abs(d2) > 1e-12 else float('nan')), flush=True)
        if abs(d1) < abs(d2) and abs(d1/d2) < 1:
            rinf = A[-1][2] + d1*(d1/d2)/(1-d1/d2)
            print("   geometric extrapolation to R_n -> infinity:  Re_c ~ %.3f" % rinf, flush=True)
if B:
    print("   RESOL  : " + " | ".join("%dx%d -> %.3f" % (a_, b_, c) for a_, b_, c, _ in B), flush=True)
    spB = max(c for _, _, c, _ in B) - min(c for _, _, c, _ in B)
    spA = (max(c for _, _, c, _ in A) - min(c for _, _, c, _ in A)) if len(A) >= 2 else float('nan')
    print("   spread: resolution %.4f   domain %.4f" % (spB, spA), flush=True)
    if spB > 0.5*spA:
        print("   *** RESOLUTION SPREAD IS COMPARABLE TO DOMAIN SPREAD -- the domain numbers are", flush=True)
        print("       resolution artefacts and NOTHING is converged. ***", flush=True)
    else:
        print("   resolution is the smaller effect; the domain trend is meaningful.", flush=True)
vals = [c for _, _, c, _ in A] + [c for _, _, c, _ in B]
if vals:
    print("\n   Re_c seen: %.3f .. %.3f   (literature ~46-47; prize window starts at 50)"
          % (min(vals), max(vals)), flush=True)

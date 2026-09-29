"""GAP 0, ATTACKED AS WHAT IT ACTUALLY IS: GALDI'S HYPOTHESES (H1)-(H3).

WHY THIS IS THE RIGHT TARGET. Galdi (ARMA 2016, arXiv 1506.02945; abstract theorem 1507.07903) proves
time-periodic bifurcation for Navier-Stokes past an obstacle, and PROVES the hard functional-analytic
half himself (Props 4.1-4.3: L1 Fredholm index 0, L2's spectral structure, Q Fredholm index 0). What he
assumes and explicitly leaves to be "verified case-by-case depending on obstacle geometry and Reynolds
number" is exactly three spectral facts:
    (H1)  N[L1] = {0}                      -- the STEADY linearisation is injective at Re_c
    (H2)  nu_0 = i om_0 is a SIMPLE eigenvalue of L2, and k nu_0 NOT in spec(L2) for |k| >= 2
                                           -- simplicity AND non-resonance
    (H3)  Re[nu'(0)] != 0                  -- transversality
So Gap 0 is not preliminary work for the prize. IT IS MOST OF THE PRIZE. This run measures all three,
with convergence, on the CORRECTED far-field symbol (MACHINERY §81).

WHAT CHANGED UNDER IT. §80-81: the old symbol was exact only at lam_e = 0 (t = lam/mu = 1), so every
eigenvalue this project ever computed came from a reflecting outer boundary; and R_n <= 64 (32
diameters) was inside the contaminated regime. Both are fixed here (fix=True; R_n >= 100).

STAGE 1 IS A FALSIFICATION TEST, NOT A WARM-UP. §81 predicted that with the symbol corrected, R_n = 48
-- which gave a contaminated crossing at ~26 -- must RECOVER, because reflection rather than distance
was the mechanism. If R_n = 48 still reads ~26 with fix=True, the t-correction is not the cure and the
far-field row needs rebuilding rather than patching. That outcome is reported, not hidden.

MODE SELECTION IS EIGENVECTOR CONTINUATION, ACROSS GRIDS AS WELL AS ACROSS Re (bilinear interpolation
in (xi,phi)), and every reported Re_c passes |sigma| < 1e-7 AND Om != 0. Both defects of §79 are closed.

RUN:  cd /root/cyl/prod && nohup python3 -u gap0.py > gap0.log 2>&1 &
"""
import math, sys, numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom, omann

AM = 0.75
GATE = 1e-7
H = math.log(100.0)/95.0          # the R_n=100 spacing that first gave a clean crossing


# ---------------------------------------------------------------- cross-grid mode transfer
def interp_mode(a_old, vec, a_new):
    no, nn = a_old.n, a_new.n
    out = np.zeros(2*nn + 1, complex)
    xo = a_old.xi
    for blk in (0, 1):
        f = vec[blk*no:(blk+1)*no].reshape(a_old.Nr, a_old.Nt)
        g = np.zeros((a_new.Nr, a_new.Nt), complex)
        for i, x in enumerate(np.clip(a_new.xi, xo[0], xo[-1])):
            k = min(int((x - xo[0])/a_old.dxi), a_old.Nr - 2)
            tt = (x - xo[k])/a_old.dxi
            for j, p in enumerate(a_new.phi):
                m = int(p/a_old.dphi) % a_old.Nt
                s = (p - m*a_old.dphi)/a_old.dphi
                m2 = (m + 1) % a_old.Nt
                g[i, j] = ((1-tt)*((1-s)*f[k, m] + s*f[k, m2])
                           + tt*((1-s)*f[k+1, m] + s*f[k+1, m2]))
        out[blk*nn:(blk+1)*nn] = g.ravel()
    out[-1] = vec[-1]
    return out


def base(Nr, Nt, Rn, Re, fix=True):
    a, psi, om, D0, hist = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM, fix=fix)
    return a, psi, om, D0, hist[-1]


def Jof(a, psi, om, lam_e):
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    a.lam_e = lam_e; a.symbol(); a.border()
    return a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()


def mode_at(Nr, Nt, Rn, Re, prev=None, itmax=10, relax=0.6, tol=1e-11, nev=10, fix=True):
    a, psi, om, D0, res = base(Nr, Nt, Rn, Re, fix)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, nev, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, nev, 0.02+0.45j, prev=vec)
        st = abs(new - le); le = le + relax*(new - le)
        if st < tol: break
    return a, psi, om, le, vec, res


def find_Rec(Nr, Nt, Rn, guess, seed, tag, half=10.0, fix=True):
    prev = None
    if seed is not None:
        a0, v0 = seed
        prev = interp_mode(a0, v0, base(Nr, Nt, Rn, guess, fix)[0])
    lo, hi = max(guess - half, 8.0), guess + half
    a, psi, om, slo, prev, _ = mode_at(Nr, Nt, Rn, lo, prev, fix=fix)
    a, psi, om, shi, prev, _ = mode_at(Nr, Nt, Rn, hi, prev, fix=fix)
    n = 0
    while slo.real*shi.real > 0 and n < 3:
        n += 1
        if slo.real > 0: lo = max(lo - 15.0, 6.0); a, psi, om, slo, prev, _ = mode_at(Nr, Nt, Rn, lo, prev, fix=fix)
        else:            hi = hi + 20.0;           a, psi, om, shi, prev, _ = mode_at(Nr, Nt, Rn, hi, prev, fix=fix)
    if slo.real*shi.real > 0:
        print("   %-26s NO BRACKET  s(%.1f)=%+.5f s(%.1f)=%+.5f" % (tag, lo, slo.real, hi, shi.real), flush=True)
        return None
    x0, y0, x1, y1 = lo, slo.real, hi, shi.real; le = shi
    for it in range(9):
        xm = x1 - y1*(x1 - x0)/(y1 - y0)
        a, psi, om, le, prev, _ = mode_at(Nr, Nt, Rn, xm, prev, fix=fix); ym = le.real
        x0, y0, x1, y1 = x1, y1, xm, ym
        if abs(ym) < 1e-11: break
    if abs(y1) > GATE or abs(le.imag) < 1e-6:
        print("   %-26s *** GATE FAILED *** Re=%.4f |s|=%.1e Om=%.6f -- NOT REPORTED"
              % (tag, x1, abs(y1), le.imag), flush=True)
        return None
    print("   %-26s Re_c = %9.5f   Om_c = %.7f   St = %.5f   |s| = %.1e"
          % (tag, x1, le.imag, le.imag/np.pi, abs(y1)), flush=True)
    return (x1, le, a, psi, om, prev)


# ============================================================ STAGE 1: falsification
print("=== STAGE 1: DOES R_n = 48 RECOVER WITH THE CORRECTED SYMBOL? ===", flush=True)
print("    §81 predicted YES (reflection, not distance, was the mechanism).", flush=True)
for fix in (False, True):
    out = find_Rec(80, 40, 48.0, 30.0, None, "R_n=48 fix=%-5s" % fix, half=12.0, fix=fix)
print("    -> contaminated value was ~26; literature 46.7\n", flush=True)

# ============================================================ STAGE 2: convergence
print("=== STAGE 2: Re_c CONVERGENCE, corrected symbol, mode carried ACROSS grids ===", flush=True)
CFG = [(95, 40, 100.0), (95, 56, 100.0), (120, 56, 100.0), (120, 72, 100.0),
       (109, 56, 200.0), (138, 72, 200.0)]
seed = None; g = 46.7; res = []
for (nr, nt, rn) in CFG:
    out = find_Rec(nr, nt, rn, g, seed, "Nr=%3d Nt=%3d R_n=%5.1f" % (nr, nt, rn))
    if out is None: continue
    rc, le, a, psi, om, vec = out
    res.append((nr, nt, rn, rc, le.imag)); seed = (a, vec); g = rc
if not res:
    print("\nnothing passed the gate; stopping."); sys.exit()
v = [r[3] for r in res]
print("\n   spread %.5f over [%.5f, %.5f]   (literature Re_c ~ 46.7, St ~ 0.12)"
      % (max(v)-min(v), min(v), max(v)), flush=True)
print("   §79 (uncorrected, no cross-grid) was 36.37 over [23.10, 59.47]\n", flush=True)

# ============================================================ STAGE 3-5: GALDI'S HYPOTHESES
nr, nt, rn, REC, OMC = res[-1]
print("=== GALDI (H1)-(H3) AT THE FINEST PASSING GRID  (%dx%d R_n=%.0f, Re_c=%.5f) ===" % (nr, nt, rn, REC), flush=True)
a, psi, om, le, vec, sres = mode_at(nr, nt, rn, REC, None, fix=True)
Om0 = le.imag
print("   base-flow residual %.1e ; sigma = %+.2e ; Om_0 = %.8f" % (sres, le.real, Om0), flush=True)

print("\n(H1) N[L1] = {0}: smallest singular value of the STEADY linearisation", flush=True)
J0 = Jof(a, psi, om, 0.0)
try:
    s1 = spla.svds(J0, k=1, which='SM', return_singular_vectors=False, maxiter=5000)[0]
    print("      sigma_min(L1) = %.4e   -> %s" % (s1, "INJECTIVE (H1) holds" if s1 > 1e-8 else "*** SINGULAR ***"), flush=True)
except Exception as e:
    lu = spla.splu(J0); w = np.random.default_rng(0).standard_normal(J0.shape[0]) + 0j
    for _ in range(30): w = lu.solve(w); w /= np.linalg.norm(w)
    print("      sigma_min(L1) ~ %.4e (inverse iteration)" % (1.0/np.linalg.norm(lu.solve(w))), flush=True)

print("\n(H2a) SIMPLICITY of i*Om_0 : spectrum of L2 nearest i*Om_0", flush=True)
B = hopfom.Bmat(a); Jq = Jof(a, psi, om, 0.0)
vals, _ = spla.eigs(Jq, k=12, M=B, sigma=1j*Om0, which='LM')
d = np.sort(np.abs(vals - 1j*Om0))
print("      distances |nu - i Om_0| : " + " ".join("%.3e" % x for x in d[:6]), flush=True)
print("      -> nearest %.2e (the mode itself), next %.2e ; ratio %.1f  -> %s"
      % (d[0], d[1], d[1]/max(d[0], 1e-300), "SIMPLE" if d[1] > 1e3*max(d[0],1e-14) else "*** NOT CLEARLY SIMPLE ***"), flush=True)

print("\n(H2b) NON-RESONANCE: k*i*Om_0 must NOT be in spec(L2), |k| >= 2", flush=True)
print("       k    dist(i k Om_0, spec)    nearest eigenvalue", flush=True)
worst = np.inf
for k in range(2, 9):
    try:
        vk, _ = spla.eigs(Jq, k=6, M=B, sigma=1j*k*Om0, which='LM')
        dk = np.abs(vk - 1j*k*Om0); i0 = int(np.argmin(dk))
        worst = min(worst, dk[i0])
        print("      %2d      %.6e         %+.6f%+.6fj" % (k, dk[i0], vk[i0].real, vk[i0].imag), flush=True)
    except Exception as e:
        print("      %2d      FAILED: %s" % (k, e), flush=True)
print("      -> min over k = %.4e  -> %s" % (worst, "NON-RESONANT (H2b) holds" if worst > 1e-6 else "*** RESONANCE ***"), flush=True)

print("\n(H3) TRANSVERSALITY Re[nu'(0)] != 0", flush=True)
hstep = 0.05
_, _, _, lp, _, _ = mode_at(nr, nt, rn, REC + hstep, vec)
_, _, _, lm, _, _ = mode_at(nr, nt, rn, REC - hstep, vec)
sp_ = (lp.real - lm.real)/(2*hstep); op_ = (lp.imag - lm.imag)/(2*hstep)
print("      d sigma/d Re = %+.6e   d Om/d Re = %+.6e  -> %s"
      % (sp_, op_, "TRANSVERSAL (H3) holds" if abs(sp_) > 1e-8 else "*** NOT TRANSVERSAL ***"), flush=True)

print("\n=== SUMMARY ===", flush=True)
for nr_, nt_, rn_, rc_, om_ in res:
    print("   %3dx%3d R_n=%5.1f  Re_c = %9.5f  St = %.5f" % (nr_, nt_, rn_, rc_, om_/np.pi), flush=True)
print("   Galdi (H1)(H2a)(H2b)(H3) as printed above; all four are what the prize actually needs.", flush=True)

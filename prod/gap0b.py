"""A2 + A3 -- Re_c CONVERGED ON THE VALIDATED OPERATOR (post-D2: j2-consistent symbol, 2nd-order Woods).

What changed since gap0.py: (1) its stage 1 cold-started with prev=None -- the §65 bug at the anchor --
and is REPLACED by a selection-free anchor: argmax Re of the lam_e=0 spectrum among oscillatory modes,
then the far field made self-consistent carrying the EIGENVECTOR (the full top-6 spectrum is printed, so
the choice is visible); (2) every eigenvalue since §80 predates the D2 fixes, so all Re_c are recomputed.

A2 (domain, h fixed ~0.0485): R_n = 100, 150, 200.     A3 (angular): Nt = 40, 56, 72, 96 at R_n = 100.
Mode carried ACROSS grids by bilinear (xi, phi) interpolation; every reported Re_c passes
|sigma| < 1e-7 AND Om != 0, else it is printed as GATE FAILED and excluded.

RUN:   cd /root/cyl/prod && nohup python3 -u gap0b.py > gap0b.log 2>&1 &
WATCH: tail -f /root/cyl/prod/gap0b.log
"""
import math, sys, numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom

AM, GATE = 0.75, 1e-7
H = math.log(100.0)/95.0

def interp_mode(a_old, vec, a_new):
    no, nn = a_old.n, a_new.n; out = np.zeros(2*nn + 1, complex); xo = a_old.xi
    for blk in (0, 1):
        f = vec[blk*no:(blk+1)*no].reshape(a_old.Nr, a_old.Nt)
        g = np.zeros((a_new.Nr, a_new.Nt), complex)
        for i, x in enumerate(np.clip(a_new.xi, xo[0], xo[-1])):
            k = min(int((x - xo[0])/a_old.dxi), a_old.Nr - 2); tt = (x - xo[k])/a_old.dxi
            for j, p in enumerate(a_new.phi):
                mm = int(p/a_old.dphi) % a_old.Nt; s = (p - mm*a_old.dphi)/a_old.dphi; m2 = (mm + 1) % a_old.Nt
                g[i, j] = (1-tt)*((1-s)*f[k, mm] + s*f[k, m2]) + tt*((1-s)*f[k+1, mm] + s*f[k+1, m2])
        out[blk*nn:(blk+1)*nn] = g.ravel()
    out[-1] = vec[-1]; return out

def base(Nr, Nt, Rn, Re):
    a, psi, om, D0, hist = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    return a, psi, om

def selfcons(a, psi, om, le, vec, itmax=14, relax=0.6, tol=1e-11):
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 10, 0.02+0.45j, prev=vec)
        st = abs(new - le); le = le + relax*(new - le)
        if st < tol: break
    return le, vec

def anchor(Nr, Nt, Rn, Re):
    a, psi, om = base(Nr, Nt, Rn, Re)
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    a.lam_e = 0.0; a.symbol()
    J = a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()
    vals, vecs = spla.eigs(J, k=12, M=hopfom.Bmat(a), sigma=0.02+0.45j, which='LM')
    o = [q for q in np.argsort(-vals.real) if abs(vals[q].imag) > 0.05]
    print("   anchor spectrum Re=%.1f: " % Re + " ".join("%+.4f%+.4fi(St %.3f)" % (vals[q].real, vals[q].imag, abs(vals[q].imag)/np.pi) for q in o[:6]), flush=True)
    i = o[0]; le, vec = selfcons(a, psi, om, vals[i], vecs[:, i])
    print("   anchor (self-consistent): %+.6f%+.6fi  St %.5f" % (le.real, le.imag, le.imag/np.pi), flush=True)
    return a, vec

def mode_at(Nr, Nt, Rn, Re, prev):
    a, psi, om = base(Nr, Nt, Rn, Re)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 10, 0.02+0.45j, prev=prev)
    le, vec = selfcons(a, psi, om, le, vec)
    return a, le, vec

def find_Rec(Nr, Nt, Rn, guess, seed, tag, half=5.0):
    a0, v0 = seed
    prev = interp_mode(a0, v0, base(Nr, Nt, Rn, guess)[0])
    lo, hi = guess - half, guess + half
    _, slo, prev = mode_at(Nr, Nt, Rn, lo, prev); _, shi, prev = mode_at(Nr, Nt, Rn, hi, prev)
    n = 0
    while slo.real*shi.real > 0 and n < 3:
        n += 1
        if slo.real > 0: lo -= 8.0; _, slo, prev = mode_at(Nr, Nt, Rn, lo, prev)
        else:            hi += 8.0; _, shi, prev = mode_at(Nr, Nt, Rn, hi, prev)
    if slo.real*shi.real > 0:
        print("   %-24s NO BRACKET s(%.1f)=%+.5f s(%.1f)=%+.5f" % (tag, lo, slo.real, hi, shi.real), flush=True); return None
    x0, y0, x1, y1 = lo, slo.real, hi, shi.real; le = shi
    for _ in range(9):
        xm = x1 - y1*(x1 - x0)/(y1 - y0); a, le, prev = mode_at(Nr, Nt, Rn, xm, prev)
        x0, y0, x1, y1 = x1, y1, xm, le.real
        if abs(y1) < 1e-11: break
    if abs(y1) > GATE or abs(le.imag) < 1e-6:
        print("   %-24s *** GATE FAILED *** Re=%.4f |s|=%.1e Om=%.5f" % (tag, x1, abs(y1), le.imag), flush=True); return None
    print("   %-24s Re_c = %9.5f   Om_c = %.7f   St = %.5f   |s| = %.1e" % (tag, x1, le.imag, le.imag/np.pi, abs(y1)), flush=True)
    return x1, le.imag, (a, prev)

print("=== ANCHOR (selection-free) at 95x48 R_n=100 ===", flush=True)
seed = anchor(95, 48, 100.0, 50.0)
out = find_Rec(95, 48, 100.0, 47.0, seed, "anchor 95x48 R100")
if out is None: sys.exit("anchor failed the gate")
g, seed0 = out[0], out[2]

print("\n=== A3: ANGULAR at R_n = 100 (Nr = 95) ===", flush=True)
A3 = []; seed = seed0
for nt in (40, 56, 72, 96):
    o = find_Rec(95, nt, 100.0, g, seed, "Nt=%3d" % nt)
    if o: A3.append((nt, o[0], o[1])); seed = o[2]
print("\n=== A2: DOMAIN, h fixed (Nt = 72) ===", flush=True)
A2 = []; seed = seed0
for rn in (100.0, 150.0, 200.0):
    nr = int(round(math.log(rn)/H))
    o = find_Rec(nr, 72, rn, g, seed, "R_n=%5.0f Nr=%3d" % (rn, nr))
    if o: A2.append((rn, o[0], o[1])); seed = o[2]

print("\n=== VERDICT ===", flush=True)
for lab, T in (("A3 angular", A3), ("A2 domain ", A2)):
    if T:
        v = [r[1] for r in T]
        print("   %s: " % lab + " | ".join("%g -> %.4f (St %.4f)" % (r[0], r[1], r[2]/np.pi) for r in T), flush=True)
        print("              spread %.4f   (literature Re_c ~ 46.7, St ~ 0.117)" % (max(v) - min(v)), flush=True)

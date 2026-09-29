"""LEDGER (d): ARE THE Im ~ 0.29 AND ~ 0.39 UNSTABLE MODES SPURIOUS?

wdiag found two eigenvalues with Re > 0 at Re = 38, R_n = 32, Nr = 60, Nt = 48:
    +0.043509 +0.292613i (St 0.0931)   and   +0.031368 +0.388276i (St 0.1236).
Re = 38 is well below any plausible onset, so genuine unstable modes there would be a real problem for an
existence proof that counts in a box around the physical branch only.

THE DISCRIMINATING TEST, and it is a clean one. A PHYSICAL mode has an R_n-independent frequency and a
grid-independent growth rate. AN ARTIFICIAL-BOUNDARY MODE DOES NOT: its frequency is set by the domain
(a standing pattern across the truncated region), so doubling R_n must move Om, and refining the grid at
FIXED R_n must not. So sweep the two knobs SEPARATELY -- the mistake of §43 (four things at once) is
exactly what this avoids.

READ IT LIKE THIS:
  Om moves with R_n and not with the grid   -> ARTIFICIAL, and it leaves as R_n grows. Harmless.
  Om fixed in R_n, sigma fixed under refinement -> PHYSICAL, and the existence argument must account
     for extra unstable modes (or the count must be taken over the whole right half plane).
  sigma shrinks under refinement with Om wandering -> DISCRETISATION NOISE; it disappears and so does
     the problem.

RUN:  cd /root/cyl/prod && SSRC_M0=40 python3 -u dcheck.py > dcheck.log 2>&1 &
"""
import numpy as np, scipy.sparse.linalg as spla, steadyom, wbox

Re = 38.0
print("Re = %.1f throughout; listing every eigenvalue with Re>0 and 0.15 < Im < 0.95" % Re, flush=True)


def scan(Nr, Nt, Rn, am, tag):
    a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=am)
    J, B = wbox.build(a, psi, om)
    found = []
    for s in (0.04+0.29j, 0.03+0.39j, 0.02+0.47j, 0.05+0.20j, 0.05+0.70j):
        try:
            v = spla.eigs(J, k=10, M=B, sigma=s, which='LM', return_eigenvectors=False)
        except Exception:
            continue
        found += [x for x in v if x.real > 0 and 0.15 < x.imag < 0.95]
    uniq = []
    for x in found:
        if not any(abs(x-y) < 1e-6 for y in uniq): uniq.append(x)
    uniq.sort(key=lambda z: z.imag)
    print("  %-30s C_D=%.4f  ->  %d unstable in band" % (tag, D, len(uniq)), flush=True)
    for x in uniq:
        print("        sigma=%+.6f  Om=%+.6f  St=%.4f" % (x.real, x.imag, x.imag/np.pi), flush=True)


print("\n--- KNOB 1: R_n at FIXED grid resolution per unit length (Om must MOVE if artificial) ---", flush=True)
for Rn, Nr in ((32.0, 60), (64.0, 72), (128.0, 84)):
    scan(Nr, 48, Rn, 0.85, "R_n=%6.1f Nr=%3d Nt=48" % (Rn, Nr))

print("\n--- KNOB 2: grid at FIXED R_n = 32 (sigma must HOLD if physical) ---", flush=True)
for Nr, Nt in ((60, 48), (90, 64), (120, 96)):
    scan(Nr, Nt, 32.0, 0.80, "Nr=%3d Nt=%3d R_n=32" % (Nr, Nt))

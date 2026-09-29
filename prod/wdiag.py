"""WHY THE BIG BOX RETURNED N = 101 WITH max|darg| = pi.

Two independent questions, one script:
  (A) DENSITY.  How many eigenvalues of the pencil actually sit in Re>0, Im in (0.2,0.8)?
      Shift-invert ARPACK at several shifts across the box; deduplicate.  If the true count is O(1)
      then N=101 was an aliased unwrap; if it is O(100) the box itself is the wrong object.
  (B) A SMALL BOX.  The total phase along a contour is the sum over ALL ~2500 roots of the angle each
      subtends, so a SMALL contour is exponentially cheaper, not just proportionally.  Test a tight box
      around the known Hopf branch and see whether it certifies at modest nside.
"""
import numpy as np, scipy.sparse.linalg as spla, steadyom, wbox, hopfom

Rn, Nr, Nt, Re = 32.0, 60, 48, 38.0
a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.80)
J, B = wbox.build(a, psi, om)
print("steady  Re=%.1f R_n=%.0f  C_D=%.4f |res|=%.1e  n=%d" % (Re, Rn, D, h[-1], J.shape[0]), flush=True)

print("\n(A) eigenvalue density near the box, shift-invert ARPACK", flush=True)
found = []
for s in (0.02+0.25j, 0.02+0.45j, 0.02+0.65j, 0.30+0.35j, 0.30+0.65j, 0.55+0.50j):
    try:
        v = spla.eigs(J, k=12, M=B, sigma=s, which='LM', return_eigenvectors=False)
    except Exception as e:
        print("   shift %s FAILED %s" % (s, e), flush=True); continue
    inbox = [x for x in v if 0.0 < x.real < 0.60 and 0.20 < x.imag < 0.80]
    print("   shift %+.2f%+.2fi -> %2d in box" % (s.real, s.imag, len(inbox)), flush=True)
    found += inbox
uniq = []
for x in found:
    if not any(abs(x-y) < 1e-6 for y in uniq): uniq.append(x)
uniq.sort(key=lambda z: -z.real)
print("   DISTINCT in box (from these shifts): %d" % len(uniq), flush=True)
for x in uniq[:15]:
    print("      %+.6f %+.6fi   St=%.4f" % (x.real, x.imag, x.imag/np.pi), flush=True)

print("\n(B) small boxes around the Hopf branch (x0 = 0 so it still detects the crossing)", flush=True)
for (x1, y0, y1) in ((0.15, 0.40, 0.52), (0.10, 0.42, 0.50), (0.06, 0.43, 0.49)):
    N, mx, ns, ok = wbox.count_box(J, B, 0.0, x1, y0, y1, nside=24, maxside=1536)
    print("   Re in (0,%.2f) Im in (%.2f,%.2f) -> N = %-6s max|darg|=%.4f nside=%5d %s"
          % (x1, y0, y1, N, mx, ns, "CERTIFIED" if ok else "NOT CERTIFIED"), flush=True)

"""ITEM 4 BY COUNTING -- SMALL BOX. Supersedes wrun.py.

WHY SMALL. wrun.py's box Re in (0,0.6) x Im in (0.2,0.8) returned N = 101 with max|darg| = 3.14: the
unwrap was SATURATED, not the answer. wdiag.py then showed by shift-invert ARPACK that the true count in
that box is O(1), so 101 was aliasing. The reason is structural: the phase along a contour is the sum
over ALL ~2500 roots of the angle each subtends, so a big box is expensive out of all proportion to what
it encloses. A TIGHT box around the Hopf branch certified at nside = 192.

THE BOX: Re in (0, 0.15) -- x0 = 0, so it still detects the crossing -- and Im in (0.40, 0.52), which
brackets the branch's Omega (0.450 at R_n=8 through 0.465 at R_n=32) with room and excludes the
low-frequency boundary modes seen at Im ~ 0.29 and ~ 0.39.

WHAT CLOSES IT: N = 0 below Re_c, N = 1 above, the SAME INTEGER under grid refinement and at R_n = 32,
64, 128. READ ONLY ROWS MARKED CERTIFIED.
"""
import numpy as np, steadyom, wbox

X0, X1, Y0, Y1 = 0.0, 0.15, 0.40, 0.52
MS = 1536
print("box: Re in (%.2f, %.2f), Im in (%.2f, %.2f)" % (X0, X1, Y0, Y1), flush=True)


def row(tag, Nr, Nt, Rn, Re, amap):
    a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=amap)
    J, B = wbox.build(a, psi, om)
    N, mx, ns, ok = wbox.count_box(J, B, X0, X1, Y0, Y1, nside=48, maxside=MS)
    print("   %-34s N = %-6s max|darg|=%.4f nside=%5d %-13s C_D=%.4f"
          % (tag, N, mx, ns, "CERTIFIED" if ok else "NOT CERTIFIED", D), flush=True)


print("\n--- 1. N vs Re,  R_n = 32, Nr=60 Nt=48 ---", flush=True)
for Re in (38.0, 44.0, 48.0, 52.0, 58.0):
    row("Re=%5.1f" % Re, 60, 48, 32.0, Re, 0.80)

print("\n--- 2. grid independence (the INTEGER must not move) ---", flush=True)
for Re in (38.0, 52.0):
    for Nr, Nt in ((60, 48), (90, 64), (120, 96)):
        row("Re=%5.1f Nr=%3d Nt=%3d" % (Re, Nr, Nt), Nr, Nt, 32.0, Re, 0.80)

print("\n--- 3. domain independence (the INTEGER must not move) ---", flush=True)
for Re in (38.0, 52.0):
    for Rn, Nr, Nt in ((32.0, 60, 48), (64.0, 72, 64), (128.0, 84, 80)):
        row("Re=%5.1f R_n=%5.0f" % (Re, Rn), Nr, Nt, Rn, Re, 0.85)

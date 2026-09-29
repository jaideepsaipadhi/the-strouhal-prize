"""THE INFORMATIVE HALF OF THE INDEPENDENCE TEST: Re = 58, where wrun2 found N = 1.

wrun2's blocks 2 and 3 refine at Re = 38 and 52, where N = 0 -- they can only confirm that nothing
spurious APPEARS. The claim that closes item 4 is that the COUNTED CROSSING survives refinement, so the
integer that has to hold still is the 1. Same box, same criterion.
"""
import numpy as np, steadyom, wbox

X0, X1, Y0, Y1 = 0.0, 0.15, 0.40, 0.52
print("box: Re in (%.2f, %.2f), Im in (%.2f, %.2f);  Re = 58 throughout" % (X0, X1, Y0, Y1), flush=True)


def row(tag, Nr, Nt, Rn, amap):
    a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, 58.0, verbose=False, amap=amap)
    J, B = wbox.build(a, psi, om)
    N, mx, ns, ok = wbox.count_box(J, B, X0, X1, Y0, Y1, nside=48, maxside=1536)
    print("   %-28s N = %-6s max|darg|=%.4f nside=%5d %-13s C_D=%.4f"
          % (tag, N, mx, ns, "CERTIFIED" if ok else "NOT CERTIFIED", D), flush=True)


print("\n--- grid independence at R_n = 32 ---", flush=True)
for Nr, Nt in ((60, 48), (90, 64), (120, 96)):
    row("Nr=%3d Nt=%3d" % (Nr, Nt), Nr, Nt, 32.0, 0.80)

print("\n--- domain independence ---", flush=True)
for Rn, Nr, Nt in ((32.0, 60, 48), (64.0, 72, 64), (128.0, 84, 80)):
    row("R_n=%5.0f" % Rn, Nr, Nt, Rn, 0.85)

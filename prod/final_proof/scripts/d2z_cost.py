"""57 sec 4: pod cost of route (a) -- structured certified inverse of the COUPLED core Jacobian (all k <= Kc), under 60 GB.
Coupling in k is pointwise in space, so the coupled matrix keeps the radial-element structure of certinv_struct with
element size Ne = (Kc+1/2) ne and interface size Sc = (Kc+1/2) s  (ne, s: per realified harmonic block; k=0 counts 1/2).
Flops per element: LU 2/3 Ne^3 + certinv rows (solve 2 Ne^3 + residual 2 Ne^3)  ~ 4.7 Ne^3.   Interfaces: block-tridiagonal S
certified recursively (same struct step), ~5 Sc^3 per interface.  Memory: dense element x 4 copies (L,|L|,L^T,factor) + one
interface triple; lean = 2 copies.  BLAS 0.13 TF/node (55), 128 cores.   usage: python3 d2z_cost.py"""
TF = 0.13e12
def cost(nk, ne, s, Kc):
    E = max(1, round(nk/(ne + s))); c = Kc + 0.5; Ne, Sc = c*ne, c*s
    fl = E*4.7*Ne**3 + (E-1)*5*Sc**3
    memf = 4*8*Ne**2/1e9; meml = 2*8*Ne**2/1e9; memS = 5*3*8*Sc**2/1e9
    base = (Kc+1)*(E*4.7*(ne)**3 + (E-1)*5*s**3)          # per-harmonic structured certinv of all k <= Kc (needed anyway)
    return E, Ne, Sc, fl, fl/TF/3600, memf, meml, memS, fl/base
print("%-8s %-5s %-4s %-3s | %-4s %-7s %-6s | %-8s %-8s %-9s | %-6s %-6s %-6s | %s" % ("n_k", "ne", "s", "Kc", "E", "Ne", "Sc", "flop", "wall h", "core-h", "GB4", "GB2", "GB_S", "x per-harm"))
for nk in (9e4, 3.5e5):
    for ne in (6000, 3000, 1500, 800):
        for Kc in (4, 8, 12, 25):
            E, Ne, Sc, fl, h, m4, m2, mS, r = cost(nk, ne, 580, Kc)
            ok = 'OK' if max(m4, mS) < 60 else ('lean' if max(m2, mS) < 60 else 'X')
            print("%-8.1e %-5d %-4d %-3d | %-4d %-7.2e %-6.0f | %-8.1e %-8.1f %-9.1e | %-6.1f %-6.1f %-6.1f | x%.0f %s" % (nk, ne, 580, Kc, E, Ne, Sc, fl, h, h*128, m4, m2, mS, r, ok))

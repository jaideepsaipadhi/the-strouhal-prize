"""CONVENTION TEST BY BENCHMARK, NOT BY READING THE SOURCE.

If nu = 2/Re is the DIAMETER-based Reynolds number, then the steady drag coefficient
must match the standard table:   Re_D = 20 -> C_D ~ 2.05 ,  Re_D = 40 -> C_D ~ 1.55.
If instead the solver's Re is RADIUS-based (i.e. it is really Re_D/2), then the C_D
we print at the label Re=20 will match the literature value at Re_D=40 (~1.55), and
at label Re=40 will match Re_D=80 (~1.17). The two hypotheses give well-separated
numbers, so one run decides it.

Also printed: the recirculation bubble length L/D, whose literature values are
L/D ~ 0.93 at Re_D=20 and ~2.25 at Re_D=40 -- an independent second check that does
not depend on how drag_of is normalised.
"""
import numpy as np, steadyom, omann

def bubble(a, psi, om):
    # separation: u_theta on the axis behind the cylinder; find where om at wall changes sign
    # bubble length from the rear stagnation: locate on theta=pi ray where u_r-ish reverses
    th = a.th; j = int(np.argmin(np.abs(np.abs(th) - np.pi)))
    ut = -steadyom.dxi(psi, a.dxi)/a.r[:, None]
    col = ut[:, j]
    s = np.sign(col[1])
    for i in range(2, a.Nr):
        if np.sign(col[i]) != s:
            return (a.r[i] - 1.0)/2.0   # in diameters, from the cylinder surface
    return float('nan')

print("LIT (diameter-based):  Re_D=20 -> C_D~2.05, L/D~0.93 | Re_D=40 -> C_D~1.55, L/D~2.25")
print("If OUR Re is radius-based, label 20 would instead look like Re_D=40.\n")
for Re in (20.0, 40.0):
    for (Nr, Nt, Rn) in ((48, 40, 32.0), (64, 48, 48.0)):
        a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75)
        print("  Re=%5.1f  Nr=%3d Nt=%3d R_n=%4.1f   C_D(drag row) = %8.5f   C_D(wall) = %8.5f   L/D = %6.3f   res=%.1e"
              % (Re, Nr, Nt, Rn, D, steadyom.drag_of(a, om), bubble(a, psi, om), h[-1]), flush=True)

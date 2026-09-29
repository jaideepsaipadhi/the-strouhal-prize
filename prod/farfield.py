"""THE FALSIFIABLE TEST OF §80: IS THE SPURIOUS INSTABILITY A TRUNCATION-DISTANCE EFFECT?

PREDICTION, STATED BEFORE THE RUN so it can fail. If the spurious leading mode is far-field
contamination, then pushing R_n from 48 (24 diameters) to 100-400 (50-200 diameters, the range
published computations of this Hopf point actually use), at FIXED h = ln(R_n)/Nr, must give:
   (P1) sigma_1(Re=20) < 0 and STAYING negative -- at Re = 20 the wake is globally stable, so this is
        not a preference, it is a correctness requirement on the operator;
   (P2) the St ~ 0.09 family, which was R_n-sensitive, gone;
   (P3) the crossing moving UP from ~24-26 toward the literature 46.7;
   (P4) the cluster loosening -- sigma_1 - sigma_2 growing, since a discretised far-field continuous
        spectrum should recede as the boundary does.
IF THESE FAIL -- in particular if sigma_1(Re=20) stays positive at R_n = 400 -- THEN THE FAULT IS THE
ABSORBING ROW ITSELF (chi, q2 at lam_e != 0) AND NOT THE TRUNCATION DISTANCE. That is the whole point
of running it: the negative outcome is as informative as the positive one and is reported as such.

NO SELECTION HEURISTIC ANYWHERE: argmax(Re) of the shift-inverted spectrum, as in lead.py.
The wake map is run BOTH at the project's fixed a = 0.75 and at omann's automatic a, because at
R_n = 400 the wake width sqrt(nu/R_n) is small and a fixed 0.75 may simply under-resolve it -- that
would masquerade as a far-field failure, so it is controlled for rather than assumed away.
"""
import math, numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom

H = math.log(48.0)/80.0          # the h of the one configuration that was stable at Re = 20


def lead(Nr, Nt, Rn, Re, am, nev=10):
    a, psi, om, D0, hist = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=am)
    if hist[-1] > 1e-8:
        return None
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    a.lam_e = 0.0; a.symbol()
    J = a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()
    vals, _ = spla.eigs(J, k=nev, M=hopfom.Bmat(a), sigma=0.02+0.45j, which='LM')
    o = np.argsort(-vals.real)
    lo = [abs(abs(vals[q].imag)/np.pi - 0.090) < 0.012 for q in range(len(vals))]
    return vals[o[0]], vals[o[1]], sum(lo), a.a


print("h held at %.5f (the R_n=48 Nr=80 value).  Re = 20: the wake is GLOBALLY STABLE," % H)
print("so sigma_1 < 0 is a CORRECTNESS REQUIREMENT, not a preference.\n")
print("  R_n     Nr   Nt  amap    sigma_1      Om_1     St_1    gap s1-s2   #(St~0.09)")
keep = []
for Rn in (48.0, 100.0, 200.0, 400.0):
    Nr = int(round(math.log(Rn)/H))
    for am, tag in ((0.75, "0.75"), (None, "auto")):
        out = lead(Nr, 40, Rn, 20.0, am)
        if out is None:
            print("  %6.1f  %4d   40  %-5s  steady solve did not converge" % (Rn, Nr, tag), flush=True); continue
        v1, v2, nlo, aused = out
        print("  %6.1f  %4d   40  %-5s  %+9.5f  %8.5f  %6.4f   %+9.5f      %d   (a=%.3f)"
              % (Rn, Nr, tag, v1.real, v1.imag, abs(v1.imag)/np.pi, v1.real - v2.real, nlo, aused), flush=True)
        if v1.real < 0: keep.append((Rn, Nr, am, tag))

print("\n(P1) sigma_1(Re=20) < 0 for: %s" % (", ".join("R_n=%.0f/%s" % (r, t) for r, _, _, t in keep) or "NOTHING"), flush=True)
if not keep:
    print("*** PREDICTION FAILED. Truncation distance is NOT the mechanism; the absorbing far-field")
    print("    row (chi, q2) is indicted instead. ***"); raise SystemExit

print("\nCROSSING OF THE LEADING MODE for the configurations that pass (P3: should move toward 46.7):", flush=True)
for Rn, Nr, am, tag in keep:
    row = []
    for Re in (20.0, 35.0, 45.0, 50.0, 60.0):
        out = lead(Nr, 40, Rn, Re, am)
        if out is None: continue
        v1, v2, nlo, _ = out
        row.append((Re, v1.real, v1.imag))
        print("   R_n=%.0f/%s  Re=%5.1f  sigma_1 = %+9.5f  St = %6.4f  gap %+8.5f"
              % (Rn, tag, Re, v1.real, abs(v1.imag)/np.pi, v1.real - v2.real), flush=True)
    for k in range(len(row)-1):
        if row[k][1] < 0 <= row[k+1][1]:
            x0, y0, _ = row[k]; x1, y1, om1 = row[k+1]
            rc = x0 - y0*(x1-x0)/(y1-y0)
            print("   *** R_n=%.0f/%s  CROSSES AT Re = %.2f   (literature 46.7) ***" % (Rn, tag, rc), flush=True)
            break
    else:
        print("   R_n=%.0f/%s  no crossing in [20,60]" % (Rn, tag), flush=True)

"""GAP 1, THE MECHANISM: THE BORDER IS O(eps), AND THAT IS THE WHOLE NEAR-SINGULARITY.

THE DERIVATION (done by hand from orbit.resid before this was written, so the run is a TEST and not a
fishing expedition). At the seed every k=1 field is O(eps), because X[2n:4n] = eps*(mode). Therefore in
the k=1 block rows:
    dF_1/dD  = 0 EXACTLY          (D enters only through `fs`, gated `if k == 0`)
    dF_1/dOm = O(eps)             (Om enters via -i k Om O[k] and via symbol() at lam_e = i k Om,
                                   both acting ON om_1, which is O(eps))
    dF_1/dRe = O(eps)             (nu Lap om_1, U_0.grad om_1, U_1.grad om_0 -- all O(eps))
and in the scalar rows:
    d amp/dOm = d amp/dRe = 0 EXACTLY   (amp = <phi,om_1> - eps mentions neither)
So the 3x3 corner rows{rd,ampR,ampI} x cols{D,Om,Re} is [[1,0,0],[0,0,0],[0,0,0]]: the (Om,Re)x(amp)
corner is IDENTICALLY ZERO. Sec 9 requires that corner to be [[-sigma',0],[-omega',1]], det = -sigma'.
It is not absent -- it is generated only through the Schur complement S = -c^H L_1^{-1} b with
c = O(1) but b = O(eps), so S = eps*(Sec 9 matrix) and

    *** PREDICTION, STATED BEFORE THE RUN:  sigma_min/sigma_max  ~  eps^2 * sigma' ***

with eps^2 sigma' = 8.2e-10 against the measured 9.2e-11 -- one factor of ~9, the slack in ||L_1^{-1}||.

THIS IS FALSIFIABLE AND THE EXPONENT IS THE TEST:
    p = 2  -> the derivation above is right; the border is doubly small and the fix is to rescale BOTH
              the amplitude rows and the (Om,Re) columns by 1/eps, or equivalently to carry the
              NORMALIZED amplitude om_1 = eps*v_1.
    p = 1  -> only one side is small; Sec 9's one-sided column scaling should then have worked, and it
              did not (best factor 3), so p = 1 would refute this account.
    p = 0  -> the near-kernel is not the border at all and this whole derivation is dead.

PART B then APPLIES the fix two ways and reports whether sigma_min actually rises:
    (i)  two-sided preconditioner  D_row = diag(1..1, 1, 1/eps, 1/eps),  D_col = diag(1..1, 1, 1/eps,
         1/eps) -- amplitude rows and (Om,Re) columns both divided by eps;
    (ii) the change of variable om_1 = eps v_1 written directly into the Jacobian, which is the
         eps-parametrisation the architecture always specified. Column scaling of the k=1 block by 1/eps
         and the amplitude row by 1/eps is exactly that change of variable.
Success criterion, stated in advance: sigma_min/sigma_max must rise to O(sigma') ~ 1e-3, i.e. by SEVEN
orders. Anything less than four orders means the border is not the only defect.
"""
import numpy as np, steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM

REC = 26.901815      # from mcont2.py, |sigma| = 4.6e-14
SP  = 3.2876e-03     # sigma' there


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


print("re-deriving the Re_c seed by continuation (never by St proximity)", flush=True)
prev = None
for Re in (20.0, 22.0, 24.0, 26.0):
    a, psi0, om0, D0, le, prev = mode_at(Re, prev)
a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; Om_c = le.imag
print("   Re_c = %.6f  sigma = %+.3e  Om_c = %.6f" % (REC, le.real, Om_c), flush=True)

om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
N = 2*n*(K+1) + 3


def build(eps):
    X = np.zeros(N, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
    X[-3] = D0; X[-2] = Om_c; X[-1] = REC
    X[2*n:3*n] = eps*ps1; X[3*n:4*n] = eps*om1
    F = orbit.resid(a, X, eps, phi)
    J = np.empty((N, N), complex); t = 1e-5
    for j in range(N):
        e = np.zeros(N, complex); e[j] = 1.0
        J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
    return F, J


print("\nPART A: the exponent p in sigma_min/sigma_max ~ eps^p", flush=True)
print("   derivation says p = 2 (border small in a ROW and a COLUMN); Sec 9 naive reading says p = 1", flush=True)
EPS = [1.25e-4, 2.5e-4, 5e-4, 1e-3, 2e-3]
rat = []
for eps in EPS:
    F, J = build(eps)
    S = np.linalg.svd(J, compute_uv=False)
    rat.append(S[-1]/S[0])
    print("   eps = %.3e   |F| = %.3e   s_max = %.4e  s_min = %.4e  RATIO = %.4e"
          % (eps, np.abs(F).max(), S[0], S[-1], S[-1]/S[0]), flush=True)
p = np.polyfit(np.log(EPS), np.log(rat), 1)[0]
print("   *** fitted exponent p = %.4f ***" % p, flush=True)
print("   p ~ 2 => derivation CONFIRMED.  p ~ 1 => one-sided, and Sec 9's scaling should have worked.", flush=True)
print("   p ~ 0 => the near-kernel is NOT the border and this account is dead.", flush=True)

print("\n   direct check of the corner: rows{rd,ampR,ampI} x cols{D,Om,Re} at eps = 5e-4", flush=True)
F, J = build(5e-4)
C = J[-3:, -3:]
print("      " + "\n      ".join("  ".join("%+.4e" % abs(C[i, j]) for j in range(3)) for i in range(3)), flush=True)
print("   predicted [[1,0,0],[0,0,0],[0,0,0]] to roundoff", flush=True)
b = J[2*n:4*n, -2:]
print("   ||dF_1/d(Om,Re)|| = %.4e   (must be O(eps) = O(5e-4), NOT O(1))" % np.linalg.norm(b), flush=True)
print("   ||dF_1/dD||       = %.4e   (must be 0 to roundoff)" % np.linalg.norm(J[2*n:4*n, -3]), flush=True)

print("\nPART B: apply the fix.  target: ratio -> O(sigma') ~ 1e-3, a rise of SEVEN orders", flush=True)
eps = 5e-4
F, J = build(eps)
S0 = np.linalg.svd(J, compute_uv=False); r0 = S0[-1]/S0[0]
print("   unscaled                      ratio = %.4e" % r0, flush=True)

# (i) two-sided: amplitude ROWS /eps and (Om,Re) COLUMNS /eps
J1 = J.copy()
J1[-2:, :] /= eps
J1[:, -2:] /= eps
S1 = np.linalg.svd(J1, compute_uv=False)
print("   (i)  two-sided row+col /eps    ratio = %.4e   gain %.2e" % (S1[-1]/S1[0], (S1[-1]/S1[0])/r0), flush=True)

# (ii) the change of variable om_1 = eps v_1: k=1 block columns /eps AND amplitude row /eps
J2 = J.copy()
J2[:, 2*n:4*n] /= eps
J2[-2:, :] /= eps
S2 = np.linalg.svd(J2, compute_uv=False)
print("   (ii) om_1 = eps v_1           ratio = %.4e   gain %.2e" % (S2[-1]/S2[0], (S2[-1]/S2[0])/r0), flush=True)

# (iii) both together
J3 = J.copy()
J3[:, 2*n:4*n] /= eps
J3[-2:, :] /= eps
J3[:, -2:] /= eps
S3 = np.linalg.svd(J3, compute_uv=False)
print("   (iii) (ii) + (Om,Re) cols /eps ratio = %.4e   gain %.2e" % (S3[-1]/S3[0], (S3[-1]/S3[0])/r0), flush=True)

print("\n   sigma' = %.4e  -- the ratio a HEALTHY bordered system should show" % SP, flush=True)
print("   ANY variant reaching ~1e-3 => the border was the whole defect and Gap 1's fix is a change", flush=True)
print("   of variable, not a new equation.  All variants stuck near 1e-10 => a second defect exists.", flush=True)

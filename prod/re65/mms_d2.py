"""D2 -- VALIDATION OF THE INTERIOR BLOCK (omann.assemble), IN TWO INDEPENDENT PARTS.

PART 1 -- THE FAR-FIELD ROW ON EXACT SOLUTIONS (no discretisation, no eigen-solve).
om = e^{x/2nu} K_m(mu r) e^{i m th} solves the far field EXACTLY at frequency lam_e. On it every term of
the outer row is om times an explicit scalar, so the row's residual divided by om is
    res = beta cos th + z K_m'/K_m - q2 - tsin*D - (j2/2z)(D^2 - beta cos th),   D = -beta sin th + i m,
with beta = R/(2nu), z = mu R, and K_m'/K_m = -K_{m-1}/K_m - m/z computed from SCALED Bessels (no overflow).
res is the error in the effective Robin coefficient of the boundary condition. Prediction (§81):
    old symbol at lam_e != 0 : |res| ~ |(z/2)(1-t^2)| ~ 10-20  (THE REFLECTION)
    new symbol               : |res| ~ m^4/z^2, i.e. tiny for the modes that carry the wake
    both at lam_e = 0        : identical and tiny.

PART 2 -- MANUFACTURED SOLUTIONS, EVERY INTERIOR AND WALL ROW, 2nd-ORDER CONVERGENCE.
psi = (1-e^{-xi})^2 e^{-xi/2} g(th) satisfies psi = psi_xi = 0 at the wall; om := -(psi_xixi+psi_thth)/r^2
satisfies the psi rows identically; the om rows are compared against the ANALYTIC linearised operator
    nu(om_xixi+om_thth)/r^2 - (Ur/r)om_xi - (Ut/r)om_th - lam_e om - (psi_th Om_xi - psi_xi Om_th)/r^2
with manufactured coefficients (Ur, Ut, Om). lam_e is COMPLEX, so the harmonic path is exercised.
Outer rows are excluded here (Part 1 tests them against the exact exterior solution instead).
border() (the drag source, psi outer row only) is stubbed: it enters no tested row.
"""
import numpy as np, sympy as sp
from scipy.special import kve
import omann

# ============================================================ PART 1
def mu_of(lam, le):
    m = np.sqrt(lam*lam + 2*lam*le + 0j)
    return m if m.real >= 0 else -m

def res_symbol(nu, le, R, m, th, fix):
    lam = 1.0/(2*nu); mu = mu_of(lam, le); z = mu*R; beta = lam*R; j2 = 1 - 1/z; c = np.cos(th)
    if fix:
        t = lam/mu
        q2 = z*(t*c - 1) - 0.5 + j2/(8*z) + j2*(z*t*t*np.sin(th)**2/2 + (t/2)*c); tsin = j2*t*np.sin(th)
    else:
        q2 = -(z/2)*(1 - c)**2 - 0.5 + j2/(8*z) + c/2; tsin = np.sin(th)       # uncapped, fairest version
    KpK = -kve(abs(m - 1), z)/kve(m, z) - m/z
    D = -beta*np.sin(th) + 1j*m
    res = beta*c + z*KpK - q2 - tsin*D - (j2/(2*z))*(D*D - beta*c)
    return res, 1.0/(1.0 - q2)

nu = 2.0/47.0
th = np.linspace(-np.pi, np.pi, 721)
wake = np.abs(th) < 0.5
print("=== PART 1: outer row on EXACT exterior solutions  (Re=47, |res| = Robin-coefficient error) ===")
print("  R_n   lam_e      m    |res| old (wake)   |res| new (wake)   |rs*res| new (all th)")
for R in (48.0, 100.0):
    for le in (0.0, 0.38j, 0.76j, 1.52j):
        for m in (0, 2, 8, 16):
            ro, _ = res_symbol(nu, le, R, m, th, False)
            rn, rs = res_symbol(nu, le, R, m, th, True)
            print("  %4.0f  %5.2fi   %3d   %13.4e     %13.4e      %13.4e"
                  % (R, le.imag if isinstance(le, complex) else 0.0, m,
                     np.abs(ro[wake]).max(), np.abs(rn[wake]).max(), np.abs(rs*rn).max()), flush=True)

# ============================================================ PART 2
omann.Ann.border = lambda self: (setattr(self, 's_src', np.zeros(self.Nt)), self)[1]

X, TH = sp.symbols('xi th', real=True)
f = (1 - sp.exp(-X))**2*sp.exp(-X/2)
g = sp.sin(TH) + sp.Rational(3, 10)*sp.cos(2*TH)
PSI = f*g
OM = -(sp.diff(PSI, X, 2) + sp.diff(PSI, TH, 2))*sp.exp(-2*X)
BIG = sp.Rational(1, 2)*sp.exp(-X)*sp.sin(TH)                    # coefficient vorticity Omega
UR = (1 - sp.exp(-2*X))*sp.cos(TH); UT = -(1 + sp.exp(-2*X))*sp.sin(TH)
NU, LE = sp.symbols('nu le')
LO = (NU*(sp.diff(OM, X, 2) + sp.diff(OM, TH, 2))*sp.exp(-2*X)
      - UR*sp.exp(-X)*sp.diff(OM, X) - UT*sp.exp(-X)*sp.diff(OM, TH) - LE*OM
      - (sp.diff(PSI, TH)*sp.diff(BIG, X) - sp.diff(PSI, X)*sp.diff(BIG, TH))*sp.exp(-2*X))
L = lambda e: sp.lambdify((X, TH, NU, LE), e, 'numpy')
fPSI, fOM, fLO = L(PSI), L(OM), L(LO)
fUR, fUT, fBx, fBt = L(UR), L(UT), L(sp.diff(BIG, X)), L(sp.diff(BIG, TH))

print("\n=== PART 2: MMS, interior + wall rows, lam_e complex (0.02+0.4i), R_n=8, wake map a=0.75 ===")
print("   Nr   Nt     psi-rows         om-rows          wall(Woods)      ratios")
prev = None; le = 0.02 + 0.4j
for Nr, Nt in ((20, 24), (40, 48), (80, 96), (160, 192)):
    a = omann.Ann(Nr, Nt, 8.0, nu, le, a=0.75, fix=True)
    XI, T = np.meshgrid(a.xi, a.th, indexing='ij'); R = np.exp(XI)
    psi = fPSI(XI, T, nu, le); om = fOM(XI, T, nu, le)
    ur, ut = fUR(XI, T, nu, le), fUT(XI, T, nu, le)
    U1 = ur*np.cos(T) - ut*np.sin(T); U2 = ur*np.sin(T) + ut*np.cos(T)
    Om0r = fBx(XI, T, nu, le)/R; Om0t = fBt(XI, T, nu, le)
    J = a.assemble(U1, U2, Om0r, Om0t)
    v = np.concatenate([psi.ravel(), om.ravel(), [0.0]]).astype(complex)
    Jv = (J @ v); n = a.n
    Pv = Jv[:n].reshape(Nr, Nt); Ov = Jv[n:2*n].reshape(Nr, Nt)
    lo = fLO(XI, T, nu, le)
    eP = np.abs(Pv[1:-1]).max()
    eO = np.abs(Ov[1:-1] - lo[1:-1]).max()
    eW = np.abs(Ov[0]).max()
    rat = "" if prev is None else "  %.2f  %.2f  %.2f" % (prev[0]/eP, prev[1]/eO, prev[2]/eW)
    print("  %4d %4d   %.4e     %.4e     %.4e  %s" % (Nr, Nt, eP, eO, eW, rat), flush=True)
    prev = (eP, eO, eW)
print("   (ratio 4.00 per doubling = 2nd order; 2.00 = 1st order)")

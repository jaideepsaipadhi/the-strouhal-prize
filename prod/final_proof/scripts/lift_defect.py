"""88 LIFT EDGE: flat-model Calderon defect D(k,m) of the joint (E-hat + L_E) Schur block.
D tau = trace at y=0 of E_{e1} * ( (vbar.grad) u_tau 1_{y>0} ),  u_tau = Oseen_U half-plane Dirichlet solution, U = e1+vbar const.
Returns sup_{|tau|=1} (2x2 operator 2-norm). Also product-form ingredients.  Float, IND.
"""
import numpy as np, sys
from scipy.integrate import quad
nu, Om = 2/65, 0.42
NQ = int(__import__("os").environ.get("NQ","16000"))
_t = (np.arange(NQ)+0.5)/NQ*np.pi - np.pi/2
GL = (_t, np.full(NQ, np.pi/NQ))   # midpoint in t, eta = sc*tan t

def solve(k, m, phi, vb, R=100.0):
    kap = m/R; w = k*Om
    U = np.array([np.cos(phi), np.sin(phi)]) + vb
    # decaying roots (y inward)
    c = -(1j*w + 1j*kap*U[0])
    disc = np.sqrt(U[1]**2 + 4*nu*(nu*kap**2 + 1j*w + 1j*kap*U[0]) + 0j)
    lam = [(U[1]+disc)/(2*nu), (U[1]-disc)/(2*nu)]
    lm = min(lam, key=lambda z: z.real)
    exps = [-kap, lm] if kap > 0 else [lm, None]
    # basis psi_j = e^{s_j y}; u = (psi', -i kap psi)
    if kap > 0:
        M = np.array([[exps[0], exps[1]], [-1j*kap, -1j*kap]], complex)  # trace(u_x,u_y) of each basis
        s_list = exps
    else:
        # m=0: u_y=0; only u_x trace; basis e^{lm y}
        s_list = [lm]
        M = None
    return kap, w, U, s_list, M

LAYER = int(__import__('os').environ.get('LAYER','0'))  # 1: divergence form, adds single layer vb_n*tau*delta(y)
def trace_op(k, m, phi, vb):
    kap, w, U, s_list, M = solve(k, m, phi, vb)
    e1 = np.array([np.cos(phi), np.sin(phi)])
    def Ehat(F, eta):
        xi = np.array([kap, eta]); x2 = kap**2+eta**2
        P = np.eye(2) - np.outer(xi, xi)/x2
        return P @ F / (1j*w + 1j*(e1@xi) + nu*x2)
    cols = []
    for j, s in enumerate(s_list):
        # u_j(y) = (s, -i kap) e^{s y}; f = (vb.grad) u = (vb_x i kap + vb_y s) u
        a = (vb[0]*1j*kap + vb[1]*s) * np.array([s, -1j*kap])
        def integrand(eta, comp, part):
            F = a / (1j*eta - s)
            v = Ehat(F, eta)[comp]
            return v.real if part == 0 else v.imag
        sc = max(abs(s), kap, 1.0)
        t, wt = GL
        eta = sc*np.tan(t); jac = sc/np.cos(t)**2
        x2 = kap**2 + eta**2
        F = a[:, None] / (1j*eta - s)                      # 2 x N
        if LAYER: F = F + (vb[1]*np.array([s, -1j*kap]))[:, None]
        dot = kap*F[0] + eta*F[1]
        PF = F - np.array([kap*np.ones_like(eta), eta])*dot/x2
        den = 1j*w + 1j*(e1[0]*kap + e1[1]*eta) + nu*x2
        out = (PF/den*jac*wt).sum(axis=1)
        cols.append(out/(2*np.pi))
    if kap > 0:
        T = np.array(cols).T @ np.linalg.inv(M)   # tau -> defect trace
        return np.linalg.norm(T, 2)
    return abs(cols[0][0]/s_list[0])

if __name__ == "__main__":
    V = float(sys.argv[1]) if len(sys.argv) > 1 else 0.25
    print(f"# LAYER={LAYER} flat-model Calderon defect D, |vbar|<={V}, nu={nu:.5f}, Omega={Om}")
    worst = 0
    for k in [290, 400, 1000, 1e4]:
        row = []
        for m in [0, 1, 10, 100, 603, 2000, 6300, 20000, 1e5]:
            best = 0
            for phi in np.linspace(0, 2*np.pi, 9)[:-1]:
                for a in np.linspace(0, 2*np.pi, 9)[:-1]:
                    vb = V*np.array([np.cos(a), np.sin(a)])
                    best = max(best, trace_op(k, m, phi, vb))
            row.append(best); worst = max(worst, best)
        print(f"k={k:>7g}  " + "  ".join(f"m{int(m)}:{d:.4f}" for m, d in zip([0,1,10,100,603,2000,6300,20000,100000], row)), flush=True)
    print(f"sup D = {worst:.4f}   (heuristic scale 2V/(nu*sqrt(K Om/nu)) = {2*V/np.sqrt(nu*290*Om):.4f})")

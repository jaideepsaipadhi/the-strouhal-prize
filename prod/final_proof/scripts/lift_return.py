"""88: the lift return edge l <- g at |k| >= K_E, and g <- P~ (fix (a) Q_DD vs fix (b) trace constant).
FLOAT / INDICATIVE. Flat per-mode models at r = 100 (y = 100 - r >= 0 interior), mode e^{i kappa x}, kappa = m/100.
  [1] norm-product route (78 §5.3): L_lg = c_l(m) (N_R rho_R + nu N_S tau_tr); loop Pi = GhE*d*G_l*L_lg
  [2] composite route (restructure R-L): M(k,m) = Tr_100 T[u_D(tau)] for the exact interior Dirichlet field
      u_D = v + l(tau), v = Sigma_gg^-1 P L l.  T = whole-plane response to the chi-commutator data on A = [98,99]
      (+ div part), p~ from Q_DD (p~ = 0) or Q_D (p~ = p - s).  Loop gain = ||M||.
  [3] v-bar flux defect of the lift/T-row (T[l] != 0 through chi F on [99,100]).
  [4] g <- P~ trace constant (fix (b)): sup_m sqrt(tanh(m/98)) * w_k * GhE*d.
"""
import math, sys, json, time
import numpy as np
from scipy import integrate
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import a4b_ttail as B

nu, Om = B.nu, B.Om
t0 = time.time()
J = json.load(open(__file__.rsplit('/', 1)[0] + '/a4b_ttail.json'))
g, e = J['g'], J['e']
GhEd = e['Gh']*e['d']                    # 1.223 (78 block GG)
G, CU = 12.0, 1.75; Uo = 1.25
KE = 290
P = (12.0, 12.0, 1.75, 0.25, 2.0)

def Ex_parts(K):
    _, rhoR, tr = B.Ex_row(K, g, P, 0.5, 5.6926, 0.0, 0.0)
    return rhoR, tr

# ---------------- [1] norm-product route
def NR_NS(k, kap, Ut, Un):
    w = k*Om + Ut*kap
    a = lambda h: nu*(kap**2 + h**2) + 1j*(w + Un*h)
    f2 = lambda h: 1/abs(a(h))**2
    f1 = lambda h: 1/abs(a(h))
    L = 50*max(1, math.sqrt(abs(w)/nu), kap)
    pts = [0.0]
    I2 = sum(integrate.quad(f2, lo, hi, limit=400)[0] for lo, hi in [(-np.inf, -L), (-L, 0), (0, L), (L, np.inf)])
    I1 = sum(integrate.quad(f1, lo, hi, limit=400)[0] for lo, hi in [(-np.inf, -L), (-L, 0), (0, L), (L, np.inf)])
    return math.sqrt(I2/(2*math.pi)), I1/(2*math.pi)

def lift_trace_ratio(m, delta=0.018):
    """c_l(m)^2 = sup ||Delta l||^2 / |tau|_c^2 over span{l0,l1}; |tau|_c^2/2pi = m^2|a0|^2/100 + 100|a1|^2."""
    which = (1,) if m == 0 else (0, 1)
    Gu, Gg, GD = B.profile_grams(delta, m, which)
    Bm = np.diag([m*m/100.0, 100.0]) if m else np.array([[100.0]])
    c = math.sqrt(B.gen_max(GD, Bm))
    Gl = KE**0.5*(nu + (KE*Om + G)*math.sqrt(B.gen_max(Gu, GD)) + CU*math.sqrt(B.gen_max(Gg, GD)))
    return c, Gl, Gu, Gg, GD, Bm

print("[0] inputs: Gh*d =", round(GhEd, 4), " G_l(78) =", round(J['G_l'], 4))
print("\n[1] norm-product route, k = K_E = 290, worst U over |U_t|,|U_n| <= 1.25")
rhoR, tr = Ex_parts(KE)
print(f"   rho_R = {rhoR:.3f}, tau_tr = {tr:.3f}  (78 §6)")
rows = []
Glmax = 0; Lmax = 0
for m in [1, 3, 10, 30, 100, 300, 603, 1000, 3000, 7900, 20000]:
    kap = m/100
    NR, NS = max((NR_NS(KE, kap, ut, un) for ut in (-Uo, 0, Uo) for un in (-Uo, 0, Uo)), key=lambda x: x[0])
    c, Gl, *_ = lift_trace_ratio(m)
    L = c*(NR*rhoR + nu*NS*tr)
    Glmax = max(Glmax, Gl); Lmax = max(Lmax, L)
    rows.append((m, NR, NS, c, Gl, L, GhEd*Gl*L))
    print(f"   m={m:6d}: N_R={NR:.4f} N_S={NS:.4f} c_l={c:9.3f}  G_l(m)={Gl:.3f}  L_lg={L:9.3f}  per-mode loop={GhEd*Gl*L:9.3f}")
print(f"   sup-product loop Gh d * sup G_l * sup L_lg = {GhEd*Glmax*Lmax:.4g}   (need < 1; 78 condition L_lg < 0.97)")

# ---------------- [2] composite route
_t = np.linspace(-np.arcsinh(3e3/1e-3), np.arcsinh(3e3/1e-3), 1)
def M_matrix(k, m, Ut=0.0, Un=0.0, press='DD', depth=1.0):
    """2x2 map tau=(tau_x,tau_y) -> T(0) (flat); A = [depth, depth+1] in y."""
    kap = m/100.0; w = k*Om + Ut*kap; Uy = -Un
    sc = min(kap, 1.0); tmax = np.arcsinh(3e3/sc); nt = int(tmax/ (0.02/3e3*sc) ) if False else 400001
    ETA = sc*np.sinh(np.linspace(-tmax, tmax, nt))
    disc = np.sqrt(Uy**2 + 4*nu*(1j*w + nu*kap**2 + 0j))
    Ds = [(Uy + disc)/(2*nu), (Uy - disc)/(2*nu)]
    D = [x for x in Ds if x.real < 0][0]
    y1, y2 = depth, depth + 1.0
    Mout = np.zeros((2, 2), complex)
    for col in range(2):
        tau = np.eye(2)[col]
        # iκc + D b = τx ; −κ c − iκ b = τy
        A2 = np.array([[1j*kap, D], [-kap, -1j*kap]]); c, b = np.linalg.solve(A2, tau)
        # field pieces: list of (vector amplitude at y (as e^{s y}), s)
        U = [(np.array([1j*kap, -kap])*c, -kap), (np.array([D, -1j*kap])*b, D)]
        pC = -(1j*w - Uy*kap)*c                       # p = pC e^{-kap y}
        # p~ on A
        if press == 'DD':
            Pt = []                                    # p~ = 0
        else:                                          # Q_D: p~ = p - s, s = al e^{-kap y} + be e^{kap y}, s(y1) = p(y1), s'(y2) = 0
            M2 = np.array([[math.exp(-kap*y1), math.exp(kap*y1)], [-kap*math.exp(-kap*y2), kap*math.exp(kap*y2)]])
            al, be = np.linalg.solve(M2, np.array([pC*math.exp(-kap*y1), 0.0]))
            Pt = [(pC - al, -kap), (-be, kap)]
        def seg(s, eta):   # ∫_{y1}^{y2} e^{(s - i eta) y} dy
            z = s - 1j*eta
            return (np.exp(z*y2) - np.exp(z*y1))/z
        def uval(y): return sum(v*np.exp(s*y) for v, s in U)
        u1, u2 = uval(y1), uval(y2)
        eta = ETA; z2 = kap**2 + eta**2
        f = np.zeros((2, eta.size), complex); h = np.zeros(eta.size, complex)
        for v, s in U:
            I = seg(s, eta)
            f += np.outer((2*nu*s - Uy)*v, I)
            h += -v[1]*I
        for a_, s in Pt:
            f[1] += -a_*seg(s, eta)
        f += np.outer(nu*u1, np.exp(-1j*eta*y1)) - np.outer(nu*u2, np.exp(-1j*eta*y2))
        a = nu*z2 + 1j*(w + Uy*eta)
        dot = (kap*f[0] + eta*f[1])/z2
        Pf = np.vstack([f[0] - kap*dot, f[1] - eta*dot])/a
        Th = Pf - 1j*np.vstack([kap*np.ones_like(eta), eta])*h/z2
        T0 = np.trapezoid(Th, eta, axis=1)
        Mout[:, col] = T0/(2*math.pi)
    return Mout

def lnorm(M, m):
    """||M|| in the l-norm (||Delta l||) coordinates: tau -> (a0,a1): u_y = -u_r = -i m a0/100, u_x = u_theta-ish = -a1."""
    if m == 0: return abs(M[0, 0])
    Jm = np.array([[0, -1], [-1j*m/100, 0]])        # tau = Jm @ a
    *_, GD, _ = lift_trace_ratio(m)
    w_, V = np.linalg.eigh(GD); Gh = V @ np.diag(np.sqrt(w_)) @ V.conj().T; Ghi = np.linalg.inv(Gh)
    Mt = Gh @ np.linalg.inv(Jm) @ M @ Jm @ Ghi
    return np.linalg.norm(Mt, 2)

print("\n[2] composite loop ||M(k,m)|| (flat, exact interior Dirichlet field, chi-commutator transmission)")
print("   sanity: depth -> 5 (transition further from 100) should shrink M like e^{-kappa*depth}")
for m in (10, 100):
    a = np.linalg.norm(M_matrix(KE, m, depth=1.0), 2); b = np.linalg.norm(M_matrix(KE, m, depth=5.0), 2)
    print(f"   m={m}: |M| depth1={a:.4g} depth5={b:.4g} ratio={b/a:.3g} (e^(-4kap)={math.exp(-4*m/100):.3g})")
res = {}
for press in ('DD', 'D'):
    worst = (0, None)
    for k in (290, 1000, 10000):
        for m in (1, 2, 5, 10, 30, 60, 100, 200, 400, 1000):
            for Ut in (-Uo, 0.0, Uo):
                for Un in (-Uo, 0.0, Uo):
                    M = M_matrix(k, m, Ut, Un, press)
                    nt, nl = np.linalg.norm(M, 2), lnorm(M, m)
                    if max(nt, nl) > worst[0]: worst = (max(nt, nl), (k, m, Ut, Un, nt, nl))
    res[press] = worst
    print(f"   Q_{press}: sup ||M|| = {worst[0]:.4g} at (k,m,Ut,Un) = {worst[1][:4]}  (trace-norm {worst[1][4]:.4g}, l-norm {worst[1][5]:.4g})")
print("   profile over m at k=290, U=0 (Q_DD / Q_D, trace norm):")
for m in (1, 3, 10, 30, 100, 300, 1000):
    print(f"     m={m:5d}: {np.linalg.norm(M_matrix(290, m, press='DD'), 2):.4g} / {np.linalg.norm(M_matrix(290, m, press='D'), 2):.4g}")

# ---------------- [3] v-bar flux defect: |T_F(0)| <= N_S(k,kap) * vbar * TV(profile) per unit |tau|, x2 (lift + interior layer)
vbar = 0.25
def TV_profile(delta=0.018, n=4000):
    co = B.hermite_profiles(delta); s = np.linspace(0, delta, n)
    out = []
    for j in (0, 1):
        a, b, c = co[j]; l = s**3*(a + b*s + c*s*s); l1 = 3*a*s**2 + 4*b*s**3 + 5*c*s**4
        out.append((np.sum(np.abs(np.diff(l1))), np.sum(np.abs(np.diff(l)))))
    return out
tv = TV_profile()
NSmax = max(NR_NS(KE, m/100, ut, un)[1] for m in (1, 100, 1000, 9700) for ut in (-Uo, Uo) for un in (-Uo, Uo))
# u_theta = -psi' : TV of psi' for l1 = 1 (lift of a unit tangential trace) ; normal part m psi/r small for m < 100/delta
defect = 2*vbar*NSmax*max(1.0, tv[1][0])
print(f"\n[3] vbar-flux defect estimate: N_S max = {NSmax:.4f}, TV(psi'_l1) = {tv[1][0]:.3f} -> defect <= {defect:.4f} (x2 for lift + interior layer)")

# ---------------- [4] fix (b): g <- P~ trace constant
th = max(math.sqrt(math.tanh(m/98)) for m in range(0, 100000))
print(f"\n[4] fix (b): ||w P(1_A grad P~)||_Y_E <= w_k sqrt(tanh(m/98)) ||grad P~||_A ; sup_m sqrt(tanh) = {th:.4f}")
for k in (290, 1000, 1e4):
    print(f"   k={k:>7}: g<-P~ = Gh d w_k = {GhEd*math.sqrt(k)*th:.4g} * theta_g/theta_P   (grows like sqrt(k): P~ slot must carry w_k)")
out = dict(GhEd=GhEd, np_rows=rows, np_loop=GhEd*Glmax*Lmax, M_DD=res['DD'][0], M_D=res['D'][0], defect=defect,
           gP_b_K=GhEd*math.sqrt(KE)*th)
json.dump(out, open(__file__.rsplit('/', 1)[0] + '/lift_return.json', 'w'), default=str, indent=1)
print(f"\n[time] {time.time()-t0:.1f}s")

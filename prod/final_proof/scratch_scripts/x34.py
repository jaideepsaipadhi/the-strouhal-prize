"""x34.py -- doc 217: patched copy of y_direct2 (y block, same Thom/log-polar discretisation, same Mcut residual, L2 quotient
output ||D G^-1 r_E||) with (a) FROZEN switch (Ubar = 0), (b) m=0 gauge 0Z (psi(R)=0, pipeline) or 0F (extra unknown c = psi_0(R),
extra row = <momentum, grad theta> = 0, i.e. single-valued pressure), (c) per-mode data classes, dense T -> exact discrete norm:
   SP : psi_d = P_m c on the whole radial grid, data f = G(chit psi_d), ||f|| := ||D psi_d||   (y_direct2 'SP' restricted to mode m)
   CM : psi_d = P_m c, c supported on r < RB, data f = G psi_d, ||f|| = ||D psi_d||            (frozen210 'core')
Output also decomposed by azimuthal mode (D commutes with the theta-DFT).  FLOAT, IND.
usage: python3 x34.py Nfile(96|192|384) frozen(0|1) gauge(0Z|0F) dcl(SP|CM) Om k mlist"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.linalg as la, sys, os, time
SD = '/root/cyl/prod/final_proof/scripts'; sys.path.insert(0, SD)
from ke_resolvent import ops, thom, fields, interp
import lr_near
Nf, FROZ, GA, DCL, OmIn, k = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], float(sys.argv[5]), int(sys.argv[6])
ml = [int(v) for v in sys.argv[7].split(',')]
nu = 2/65; RD = 100.; RA, RB, RCP, RC = 28.9, 34.7, 37., 50.
zf = [f for f in os.listdir(SD) if f.startswith('db_orbit_R100_') and f.endswith(f'_N{Nf}.npz')][0]
z = np.load(os.path.join(SD, zf)); Om = OmIn if OmIn > 0 else float(z['Om']); lr_near.Om = Om
xi0, th0 = z['xi'], z['th']; Nth = int(Nf); hx0 = xi0[1]-xi0[0]
n = int(round(np.log(RD)/hx0)); hx = np.log(RD)/n; hth = 2*np.pi/Nth; xi = hx*np.arange(n+1); m = n-1; N = m*Nth
def smooth(r, a_, b_):
    t = np.clip((np.log(r)-np.log(a_))/np.log(b_/a_), 0, 1); return 3*t*t-2*t**3
F = fields(xi0, th0, z['PS0'], z['OM0'])
X = np.repeat(xi[1:n], Nth); T = np.tile(hth*np.arange(Nth), m); r = np.exp(X)
if FROZ:
    Uf = lambda X_, T_: (0*X_, 0*X_, 0*X_, 0*X_); wb = 0*X
else:
    Uf = lambda X_, T_: tuple(interp(xi0, th0, F[q], np.minimum(X_, xi0[-1]), T_) for q in ('px', 'pt', 'wx', 'wt'))
    wb = interp(xi0, th0, z['OM0'], X, T)
O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
D = O['D'].tocsr(); G = (D.T@D).tocsc(); Glu = sla.splu(G)
def Gsolve(v): return Glu.solve(v.real)+1j*Glu.solve(v.imag)
cut = 1-smooth(r, RCP, RC); Cut = sp.diags(cut); chit = 1-smooth(r, RA, RB)
J11, J12, J21, J22 = lr_near.Jac(Uf, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx)
px, pt, wx, wt = Uf(X, T)
S = sp.bmat([[J11, J12], [J21, J22]], format='csc').astype(complex)
Mcut = (J21@Cut - J22@(J11@Cut)).tocsr()
lam = 1j*Om*k
if GA == '0F':
    last = np.arange((m-1)*Nth, N); first = np.arange(Nth)
    w0 = -2*np.exp(-2*xi[0])/hx**2; wn = -2*np.exp(-2*xi[n])/hx**2
    col = np.zeros(2*N, complex)
    col[last] = np.exp(-2*X[last])/hx**2                                   # J11: Dxx psi_n
    col[N+last] = -wt[last]/(2*hx) + pt[last]*(-wn/(2*hx)) - nu*(-wn/hx**2)  # J21: -wt Dx, Thom omega_n = wn(psi_{n-1}-c)
    # row: -2pi lam c - 2pi nu (mean om_n - mean om_0) + hx hth sum(om pt + wb Dt psi) = 0
    row = np.zeros(2*N+1, complex)
    row[last] += -hth*nu*wn; row[first] += hth*nu*w0          # -2pi nu mean(wn psi_{n-1}) + 2pi nu mean(w0 psi_1)
    row[N:2*N] += hx*hth*pt
    row[:N] += hx*hth*(O['Dt'].T@wb)
    row[2*N] = -2*np.pi*lam + hth*Nth*nu*wn                   # c terms: -2pi lam c - 2pi nu(-wn c)... (sign below)
    row[2*N] = -2*np.pi*lam - 2*np.pi*nu*(-wn)
    A = sp.bmat([[S, sp.csc_matrix(col[:, None])], [sp.csc_matrix(row[None, :2*N]), sp.csc_matrix([[row[2*N]]])]], format='csc')
else:
    A = S
lu = sla.splu(A.tocsc(), permc_spec='COLAMD'); ex = A.shape[0]-2*N
P = np.exp(1j*np.outer(np.arange(Nth), [0]))
res = {}
for mm in ml:
    ph = np.exp(1j*mm*hth*np.arange(Nth))
    sel = np.arange(m) if DCL == 'SP' else np.where(np.exp(xi[1:n]) < RB)[0]
    p = len(sel)
    Pm = sp.kron(sp.eye(m, format='csr')[:, sel], sp.csr_matrix(ph[:, None])).tocsc()   # N x p
    Gram = (Pm.conj().T@(G@Pm)).toarray(); Rq = la.cholesky((Gram+Gram.conj().T)/2)     # ||D Pm c|| = ||Rq c||
    Cin = la.solve_triangular(Rq, np.eye(p))                                           # c = Cin q
    PsiC = lambda a, b: Pm@Cin[:, a:b]                                                                       # N x p
    Srow = np.where((r > RCP*np.exp(-4*hx)) & (r < RC*np.exp(4*hx)))[0]
    RS = np.zeros((len(Srow), p), complex); leak = 0.0; CH = 16
    for j0 in range(0, p, CH):
        Fd = G@((chit[:, None] if DCL == 'SP' else 1)*PsiC(j0, j0+CH))
        q_ = Fd.shape[1]
        sol = lu.solve(np.vstack([np.zeros((N, q_)), Fd, np.zeros((ex, q_))]).astype(complex))[:N]
        rE = Mcut@sol - Cut@Fd
        RS[:, j0:j0+q_] = rE[Srow]; tot = np.linalg.norm(rE); leak = max(leak, np.sqrt(max(tot**2 - np.linalg.norm(rE[Srow])**2, 0))/tot)
    def Gin(M_):
        full = np.zeros((N, M_.shape[1]), complex); full[Srow] = M_
        return np.column_stack([Gsolve(full[:, j]) for j in range(M_.shape[1])])
    Gram = np.zeros((p, p), complex)
    for j0 in range(0, p, CH):
        Gram[:, j0:j0+CH] = RS.conj().T@Gin(RS[:, j0:j0+CH])[Srow]
    ev, evec = la.eigh((Gram+Gram.conj().T)/2); s_ = [np.sqrt(max(ev[-1], 0))]
    full = np.zeros(N, complex); full[Srow] = RS@evec[:, -1]; top = Gsolve(full)
    # output decomposition by mode
    pe = np.fft.fft(top.reshape(m, Nth), axis=1)/Nth
    en = {}
    for q in range(Nth):
        v = np.outer(np.ones(1), 1)  # placeholder
    for q in sorted(set([0, 1, 2, 3, mm % Nth, (-mm) % Nth, (mm+1) % Nth, (mm-1) % Nth])):
        comp = np.outer(pe[:, q], np.exp(1j*q*hth*np.arange(Nth))).ravel()
        en[q if q <= Nth//2 else q-Nth] = np.linalg.norm(D@comp)/s_[0]
    flux = (sol[-1] if False else None)
    res[mm] = s_[0]
    print(f"[leak {leak:.1e}] N{Nf} froz={FROZ} {GA} {DCL} Om={Om:.5f} k={k} m={mm:3d}: ||E_m|| = {s_[0]:.4e}   out-mode share " +
          " ".join(f"{q}:{v:.3f}" for q, v in sorted(en.items())), flush=True)

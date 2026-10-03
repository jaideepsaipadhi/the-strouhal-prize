"""347: measure ||rho_h,0||_N (k = 0 core residual in the Neumann-dual flux (+) FORCE norm N, doc 306 sec.4) of an orbit.

Definition (347 sec.2).  rho_h,0 = L_w u~ + grad p~ - chi~1 y at k = 0, u~ = core solution continued by the transparent
exterior field.  Split (306 sec.3, 326 sec.4, 347 sec.2):
  (I)  r_int,h : interior Galerkin rows (non-trace dofs + the q=2 c-row), k = 0, IN-SPACE part:
                 ||r_int,h||_N,h = sup_{phi in V_h} <rho, A phi>/||grad A phi|| = ( sum_m beta_m^* W_m^{-1} beta_m )^{1/2},
                 W_m = Gram of grad(A phi_j) on D2 (Neumann: test fields not zero at R).  Lower bound for the true r_int;
                 the out-of-space part is Z1^c (certinv2), NOT measurable from the residual.
  (A)  row-A residual a_m (m != 0) = R psi_r + |m| psi - src  <=>  tangential-velocity jump j_m = a_m / R on r = R.
                 Repaired by a C^1 collar psi_c = j R? s delta (1-s)^2 (s = (r-R)/delta) outside R; rho_A = L u_c,
                 ||rho_A||_N <= sum_m (nu ||grad u_c,m|| + U ||u_c,m||) minimised over delta  [IND constant, exact quadrature].
  (B)  row-B residual b_m = R(om_r - X0 om) (exact arb X0 row): Lemma 326-N
                 ||rho_B||_N <= sqrt(pi) nu R (sum_{m!=0}|b_m|^2/m^2)^{1/2} + 2 pi nu R (|b_1| + |b_-1|)   (last = force)
  (T)  arb table radius (--k0tab with 'Xrad'): R ||Xrad||_2 ||om_0|| through Lemma 326-N  (majorant)
  (E)  band edge |m| > M (--oob c-vector, 313/326): sqrt(pi) nu R S_0/(M+1), S_0 = R sum c(m')|om_0,m'|
Newton conversion constants (347 sec.3): ||rho_h,0||_in-space <= C_int |R_int|_2 + C_B |R_B|_2 + C_A |R_A|_2 are printed.
usage: python3 rho347.py ORBIT.npz [--k0tab=F] [--oob=F] [--U=1.2] [--json=F]
"""
import sys, os, json, time
import numpy as np
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict((a[2:].split("=") + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
z = np.load(args[0], allow_pickle=True); meta = json.loads(str(z['meta'])); x = z['x']
os.environ['GAL_R'] = repr(float(meta.get('R', 100.0))); os.environ['GAL_RE'] = repr(float(meta.get('Re', 65.0)))
for key, env in (('bc_m0', 'GAL_BC_M0'), ('dtn_k0', 'GAL_DTN_K0'), ('dtn_knz', 'GAL_DTN_KNZ')):
    if meta.get(key) is not None:
        if os.environ.get(env) not in (None, '', str(meta[key])):
            sys.exit("rho347: env %s=%s but checkpoint meta %s=%s -- refusing" % (env, os.environ[env], key, meta[key]))
        os.environ[env] = str(meta[key])
    else:
        print("[rho347] WARNING: meta has no %s; env %s=%s" % (key, env, os.environ.get(env, '(default)')))
if meta.get('dtn_knz') == 'arb':
    os.environ['GAL_DTN_KNZ_OMEGA'] = meta['dtn_knz_omega_hex']
if meta.get('dtn_anchor') is not None: os.environ['GAL_DTN_ANCHOR'] = repr(float(meta['dtn_anchor']))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gal')); sys.path.insert(0, os.path.join(HERE, '..'))
import gal_core as gc, gal_bc as gb
import scipy.linalg as la
t0 = time.time()
size = meta['size']['spec'] if isinstance(meta.get('size'), dict) else meta['size']
core = gc._core_for(size); c, Om = gc.unpack_x(x, size)
b, M, n, K = core.basis, core.M, core.n, core.K
R = float(b.nodes[-1]); nu = 2.0 / float(meta.get('Re', 65.0)); U = float(opts.get('U', 1.2))
Rres = core.residual(c, Om)[K]                                  # (2M+1, n), k = 0
ti = b.trace_idx
edge = np.zeros(n, bool); edge[ti[0]] = True; edge[ti[1]] = True
rows = np.where(~edge)[0]
mm = np.arange(-M, M + 1)
print(f"[rho347] {args[0]} size {size} R={R:g} Om={Om:.10f} bc_m0={gb.m0_edge()} dtn_k0={gb.k0_dtn_mode()} "
      f"|R_k0|_2={np.linalg.norm(Rres):.3e} (meta res {meta.get('res')})", flush=True)

# ---- (I) interior in-space residual in N_h (Gram of grad A phi), per m; conversion constant 1/sqrt(lam_min W)
r_, w_ = b.quad(core.npts); W2 = 2 * np.pi * w_ * r_; h_ = 1e-6 * r_
TFp, TFm, TF0 = core.test_fields(r_ + h_), core.test_fields(r_ - h_), core.test_fields(r_)
def gramW(im, m):
    Ar, At = TF0[0][im][:, rows], TF0[1][im][:, rows]
    dAr = (TFp[0][im][:, rows] - TFm[0][im][:, rows]) / (2 * h_[:, None])
    dAt = (TFp[1][im][:, rows] - TFm[1][im][:, rows]) / (2 * h_[:, None])
    a1 = (1j * m * Ar - At) / r_[:, None]; a2 = (1j * m * At + Ar) / r_[:, None]
    G = sum((f.conj().T * W2) @ f for f in (dAr, dAt, a1, a2)); return (G + G.conj().T) / 2
Nint2, Cint, Rint2 = 0.0, 0.0, 0.0
for im, m in enumerate(mm):
    beta = Rres[im, rows]
    if not np.any(beta): continue
    Wm = gramW(im, m); ev, V = la.eigh(Wm)
    keep = ev > 1e-13 * ev[-1]
    q = V[:, keep].conj().T @ beta
    Nint2 += float(np.sum(np.abs(q) ** 2 / ev[keep])); Rint2 += float(np.sum(abs(beta) ** 2))
    Cint = max(Cint, 1 / np.sqrt(ev[keep][0]))
N_int = np.sqrt(Nint2)
print(f"(I) interior in-space: |R_int|_2 {np.sqrt(Rint2):.3e} -> ||r_int,h||_N,h {N_int:.3e}   (C_int = max_m lam_min(W_m)^-1/2 = {Cint:.3e})")

# ---- (B) row B, Lemma 326-N
bB = Rres[:, ti[1]]; nz = mm != 0
T_ = gb.trace_coeffs(b, c, R)[K].T.copy() + gb._base_trace(R, M); om_, omr_ = gb.omega_from_psi(T_, R, M)
if opts.get('k0tab'):                       # true in-band transparency defect vs the exact arb X0 (= Newton row only if dtn_k0=arb)
    Xt = np.load(opts['k0tab'])['X']
    if Xt.shape[0] == 2 * M + 1:
        dtrue = R * (omr_ - Xt @ om_); dtrue[M] = bB[M]
        print(f"(B) Newton row-B |b|_2 {np.linalg.norm(bB):.3e}; transparency defect vs arb X0 |delta|_2 {np.linalg.norm(dtrue):.3e} (used)")
        bB = dtrue
elif gb.k0_dtn_mode() != 'arb':
    print("(B) WARNING: dtn_k0 != arb and no --k0tab: the Newton row-B residual is NOT the transparency defect (symbol remainder missing)")
NB = np.sqrt(np.pi) * nu * R * np.sqrt(np.sum(abs(bB[nz]) ** 2 / mm[nz] ** 2))
FB = 2 * np.pi * nu * R * (abs(bB[M + 1]) + abs(bB[M - 1]))
CB = np.sqrt(np.pi) * nu * R + 2 * np.pi * nu * R * np.sqrt(2)
print(f"(B) row B: |b|_2 {np.linalg.norm(bB):.3e} (m=0 entry {abs(bB[M]):.1e}, outside Fix(S) at k=0) -> N {NB:.3e} + |F| {FB:.3e}"
      f"   (C_B <= sqrt(pi) nu R + 2 sqrt2 pi nu R = {CB:.3e})")

# ---- (A) row A via C^1 collar (IND constant)
s = np.linspace(0, 1, 2001); ws = np.full_like(s, s[1]); ws[[0, -1]] /= 2
def collar_cost(m, j=1.0):
    best = np.inf
    for dl in R * np.geomspace(1e-3, 1.0, 60):
        rr = R + dl * s
        psi = j * dl * s * (1 - s) ** 2; p1 = j * (1 - s) * (1 - 3 * s); p2 = j * (-4 + 6 * s) / dl
        ur = 1j * m * psi / rr; ut = -p1
        dur = 1j * m * (p1 / rr - psi / rr ** 2); dut = -p2
        a1 = (1j * m * ur - ut) / rr; a2 = (1j * m * ut + ur) / rr
        g = 2 * np.pi * np.sum(ws * rr * (abs(dur) ** 2 + abs(dut) ** 2 + abs(a1) ** 2 + abs(a2) ** 2)) * dl
        l2 = 2 * np.pi * np.sum(ws * rr * (abs(ur) ** 2 + abs(ut) ** 2)) * dl
        best = min(best, nu * np.sqrt(g) + U * np.sqrt(l2))
    return best
aA = Rres[:, ti[0]].copy(); aA[M] = 0                           # m = 0 flux row is a Galerkin row (never row A)
cA = np.array([collar_cost(m) / R if m != 0 else 0.0 for m in mm])   # per unit a_m (j = a/R)
NA_ = float(np.sum(cA * abs(aA)))
print(f"(A) row A: |a|_2 {np.linalg.norm(aA):.3e} -> N <= {NA_:.3e}   (C_A = max_m c_A(m) = {cA.max():.3e}; c_A(1) {cA[M+1]:.3e}, c_A(M) {cA[-1]:.3e})  [IND]")

# ---- (T), (E): orbit trace of omega at k = 0 (incl. base)
T = gb.trace_coeffs(b, c, R)[K].T.copy() + gb._base_trace(R, M)
om, omr = gb.omega_from_psi(T, R, M)
NT = NE = float('nan')
if opts.get('k0tab'):
    d = np.load(opts['k0tab'])
    if 'Xrad' in d.files:
        NT = np.sqrt(np.pi) * nu * R * R * np.linalg.norm(d['Xrad'], 2) * np.linalg.norm(om) * (1 + 2 * np.sqrt(2 * np.pi))
if opts.get('oob'):
    cc = np.load(opts['oob'])['c'] if opts['oob'].endswith('.npz') and 'c' in np.load(opts['oob']).files else np.load(opts['oob'])['c0']
    if len(cc) == len(om):
        S0 = R * float(cc @ abs(om)); NE = np.sqrt(np.pi) * nu * R * S0 / (M + 1)
tail = float(np.linalg.norm(om[abs(mm) > int(0.75 * M)]) / max(np.linalg.norm(om), 1e-300))
print(f"(T) table radius -> N {NT:.3e}    (E) band edge -> N {NE:.3e}   [|om_0| {np.linalg.norm(om):.3e}, tail>3M/4 {tail:.2e}]")
inspace = N_int + NB + FB + NA_ + (0 if np.isnan(NT) else NT)
tot = inspace + (0 if np.isnan(NE) else NE)
print(f"||rho_h,0||_N  >=/~  in-space {inspace:.3e}  + band edge {NE:.3e}  = {tot:.3e}   (+ Z1^c out-of-space: NOT measured here)")
for amp, lab in ((1.38e4, 'c_S2 N_A (326)'),):
    print(f"loop {lab} {amp:.3g} * {tot:.3e} = {amp * tot:.3e}  vs eps 0.05 ; target ||rho||_N <= {0.05 / amp:.2e} -> "
          f"{'PASS' if amp * tot <= 0.05 else 'FAIL'}")
print(f"[{time.time() - t0:.1f}s]")
if opts.get('json'):
    json.dump(dict(orbit=args[0], size=size, Om=Om, N_int=N_int, C_int=Cint, N_B=NB, F_B=FB, C_B=CB, N_A=NA_, C_A=float(cA.max()),
                   N_tab=NT, N_edge=NE, total=tot), open(opts['json'], 'w'), indent=1)

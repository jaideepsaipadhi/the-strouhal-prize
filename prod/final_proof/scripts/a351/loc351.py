"""351 (from 347 na347): localized loop gains on Fix(S) (k = 0) -- copy of a326/na326.py plus S2-localized Grams (doc 347 sec.1.3).
Appended: N_grad,S2 = ||grad u||_{L2(S2)} gain, N_0,S2 = ||u||_{L2(S2)} gain, and the composite
  G_S2 = sup (a1 ||grad u||_S2 + a0 ||u||_S2)/||rho||_N <= sqrt2 * sigma_max([a1 grad; a0 id]_S2 J0^-1)  (a1 = (2 nu + 1)... see 347).
usage adds --s2 20,30 --a1 --a0.
--- original na326 doc ---
326 (d): N_A^h on the Fix(S) subspace the NK map lives on, with a production-feasible assembly.

Same definition as a309/na309.py (306 sec.4 class N; K = per-m Gram of grad u, W = per-m Gram of grad(A phi_i) over interior
rows, edge rows carry 0), but:
  (1) J0 restricted to Fix(S) (b8_orbit's packing: c[0,m] = i y_m, c[0,-m] = -i y_m, m = 1..M; rows = Im of outputs m >= 1),
      assembled by b8_block.packed_block (drag eliminated = gal_jac.block(0,0), bit-checked by b8_block selftest).  na309's
      gal_jac.block allocates (2bm+1)(2M+1) n^2 complex = ~160 GB at 23,14,128 and cannot run at production size.
      Packed: y real, dim M n (35 456 at 23,14,128,8) -> dense LU, 10 GB, minutes.
  (2) Gram reduction for c = i y (+-m):  ||grad u||^2 = sum_{m>=1} y_m^T (2 Re K_m) y_m;  data b_m = i beta_m, b_{-m} = -i beta_m
      (Fix(S) residual parity):  ||b||_{W^-1}^2 = sum_{m>=1} beta_m^T (2 Re W_m^{-1}) beta_m.
  (3) the BC / DtN convention is taken FROM THE CHECKPOINT META and the process env must agree (refuses otherwise).
  N_A^h,S := || (2ReK)^{1/2} Lp^{-1} P_int (2 Re W^{-1})^{-1/2} ||_2.  Also reports the top singular vector's per-m weight.
usage: python3 na347.py ORBIT.npz [--k 4] [--full-check]   (--full-check: also na309's full-coordinate value, small sizes only)"""
import sys, os, json, argparse, time
import numpy as np
ap = argparse.ArgumentParser()
ap.add_argument('npz'); ap.add_argument('--k', type=int, default=4)
ap.add_argument('--s2', default='20,30'); ap.add_argument('--a1', type=float, default=float('nan')); ap.add_argument('--a0', type=float, default=float('nan'))
ap.add_argument('--full-check', dest='full', action='store_true')
a = ap.parse_args()
z = np.load(a.npz, allow_pickle=True); meta = json.loads(str(z['meta'])); x = z['x']
os.environ['GAL_R'] = repr(float(meta.get('R', 100.0))); os.environ['GAL_RE'] = repr(float(meta.get('Re', 65.0)))
for key, env in (('bc_m0', 'GAL_BC_M0'), ('dtn_k0', 'GAL_DTN_K0'), ('dtn_knz', 'GAL_DTN_KNZ')):
    if meta.get(key) is not None:
        if os.environ.get(env) not in (None, '', str(meta[key])):
            sys.exit("na347: env %s=%s but checkpoint meta %s=%s -- refusing (309 sec.1.4)" % (env, os.environ[env], key, meta[key]))
        os.environ[env] = str(meta[key])
    else:
        print("[na347] WARNING: checkpoint meta has no %s; using env %s=%s" % (key, env, os.environ.get(env, '(default)')), flush=True)
if meta.get('dtn_knz') == 'arb':
    os.environ['GAL_DTN_KNZ_OMEGA'] = meta['dtn_knz_omega_hex']
if meta.get('dtn_anchor') is not None: os.environ['GAL_DTN_ANCHOR'] = repr(float(meta['dtn_anchor']))
os.environ.setdefault('B8_DENSE_MAX', '60000')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gal')); sys.path.insert(0, os.path.join(HERE, '..'))
import gal_core as gc, gal_bc as gb
import b8_block as BB
import scipy.linalg as la, scipy.sparse.linalg as sla
t0 = time.time()
size = meta['size']['spec'] if isinstance(meta.get('size'), dict) else meta['size']
core = gc._core_for(size); c, Om = gc.unpack_x(x, size)
gc.set_phase_ref(size, c)
b, M, n = core.basis, core.M, core.n
print(f"[na347] {a.npz}: size {size} R={core.R:g} Om={Om:.10f} bc_m0={gb.m0_edge()} dtn_k0={gb.k0_dtn_mode()} "
      f"dtn_knz={gb.knz_dtn_mode()} rowB(k!=0)={gb.resolve_dtn(M)}", flush=True)
Lp, _, ex = BB.packed_block(core, c, Om, 0, drag_border=True)
Lp = Lp.toarray() if hasattr(Lp, 'toarray') else np.asarray(Lp)
N = Lp.shape[0]
print(f"[na347] packed J0 (Fix(S)) n = {N} dense={ex['dense']}  [{time.time()-t0:.1f}s]", flush=True)
ti = b.trace_idx
edge_loc = np.zeros(n, bool); edge_loc[ti[0]] = True; edge_loc[ti[1]] = True
r, w = b.quad(core.npts)
P = [b.eval(r, d) for d in range(3)]; PB = P
W2 = 2 * np.pi * w * r
_h = 1e-6 * r
_TF = (core.test_fields(r + _h), core.test_fields(r - _h), core.test_fields(r))
mv = core.mv.astype(int)
def gramK(m):
    ur = 1j * m * P[0] / r[:, None]; ut = -P[1]
    dur = 1j * m * (P[1] / r[:, None] - P[0] / r[:, None] ** 2); dut = -P[2]
    a1 = (1j * m * ur - ut) / r[:, None]; a2 = (1j * m * ut + ur) / r[:, None]
    return sum((f.conj().T * W2) @ f for f in (dur, dut, a1, a2))
def gramW(im, m, rows):
    (Arp, Atp), (Arm, Atm), (Ar, At) = _TF
    Ar, At = Ar[im][:, rows], At[im][:, rows]
    dAr = ((Arp - Arm)[im][:, rows]) / (2 * _h[:, None]); dAt = ((Atp - Atm)[im][:, rows]) / (2 * _h[:, None])
    a1 = (1j * m * Ar - At) / r[:, None]; a2 = (1j * m * At + Ar) / r[:, None]
    return sum((f.conj().T * W2) @ f for f in (dAr, dAt, a1, a2))
rows = np.where(~edge_loc)[0]
UK, LW, AINV = [], [], []
for m in range(1, M + 1):
    im = M + m
    K = gramK(m); K = (K + K.conj().T) / 2
    UK.append(la.cholesky(2 * K.real, lower=False))                       # (2 Re K)^{1/2}, upper
    Wm = gramW(im, m, rows); Wm = (Wm + Wm.conj().T) / 2
    ev = la.eigvalsh(Wm)
    Ainv = 2 * la.inv(Wm + 1e-14 * ev[-1] * np.eye(len(rows))).real      # 2 Re W^{-1}
    Ainv = (Ainv + Ainv.T) / 2
    LW.append(la.cholesky(la.inv(Ainv), lower=True)); AINV.append(Ainv)                      # (2 Re W^{-1})^{-1/2}
print(f"[na347] Grams built  [{time.time()-t0:.1f}s]", flush=True)
lu = la.lu_factor(Lp, overwrite_a=True, check_finite=False)
del Lp
nr = len(rows)
def inj(g):
    bb = np.zeros(N)
    for i in range(M):
        bb[i * n + rows] = LW[i] @ g[i * nr:(i + 1) * nr]
    return bb
def injT(bb):
    return np.concatenate([LW[i].T @ bb[i * n + rows] for i in range(M)])
def Kh(y):  return np.concatenate([UK[i] @ y[i * n:(i + 1) * n] for i in range(M)])
def KhT(v): return np.concatenate([UK[i].T @ v[i * n:(i + 1) * n] for i in range(M)])
T = sla.LinearOperator((N, M * nr), matvec=lambda g: Kh(la.lu_solve(lu, inj(np.ravel(g)), check_finite=False)),
                       rmatvec=lambda v: injT(la.lu_solve(lu, KhT(np.ravel(v)), trans=1, check_finite=False)), dtype=float)
U, s, Vt = sla.svds(T, k=a.k, tol=1e-10) if a.k > 0 else (np.ones((N, 1)), np.array([np.nan]), None)
o = np.argsort(s)[::-1]; s = s[o]; U = U[:, o]
wm = np.array([np.linalg.norm(U[i * n:(i + 1) * n, 0]) ** 2 for i in range(M)])
top = np.argsort(wm)[::-1][:5] + 1
print(f"[na347] N_A^h,S = {s[0]:.6e}   (next: {', '.join('%.4e' % v for v in s[1:])});  1/nu = {core.nu**-1:.4f}  [{time.time()-t0:.1f}s]")
print(f"[na347] top singular vector: energy share by m (largest): " + ", ".join("m=%d %.3f" % (m, wm[m - 1]) for m in top), flush=True)

# ------------------------------------------------------------------ 351: input-localized x output-localized gains
import itertools
nodes = np.array(b.nodes); E = len(b.elems)
print("[351] elements:", " ".join(f"{i}:[{a_:.3g},{b_:.3g}]" for i, (a_, b_) in enumerate(b.elems)), flush=True)
def dof_span(j):
    e = b.elem_of(j)
    for (i, q), jj in b.vertex_idx.items():
        if jj == j: return max(i - 1, 0), min(i, E - 1)
    return e, e
span = np.array([dof_span(j) for j in range(n)])
def beta_m(m, a_, b_, N=32):
    x_, wx = np.polynomial.legendre.leggauss(N + 12)
    rq = (a_ + b_) / 2 + (b_ - a_) / 2 * x_; jac = (b_ - a_) / 2; W = wx * jac * rq
    L = np.polynomial.legendre
    Pn = np.array([L.legval(x_, np.eye(N)[i]) for i in range(N)])
    dPn = np.array([L.legval(x_, L.legder(np.eye(N)[i])) for i in range(N)]) / jac
    bub = 1 - x_ ** 2; dbub = -2 * x_ / jac
    phi = bub[None] * Pn; dphi = dbub[None] * Pn + bub[None] * dPn
    Z = np.zeros_like(phi)
    Vr = np.vstack([phi, Z]); Vt = np.vstack([Z, phi]); dVr = np.vstack([dphi, Z]); dVt = np.vstack([Z, dphi])
    g_ = [dVr, dVt, (1j * m * Vr - Vt) / rq, (1j * m * Vt + Vr) / rq]
    A = sum((f.conj() * W) @ f.T for f in g_)
    q = Pn[:N - 1]; Mq = (q * W) @ q.T
    div = dVr + Vr / rq + 1j * m * Vt / rq
    B = (q * W) @ div.T
    S = B @ np.linalg.solve(A, B.conj().T); S = (S + S.conj().T) / 2
    return float(np.sqrt(max(la.eigvalsh(S, Mq)[0], 0)))
def sqrtpsd(G):
    G = (G + G.T) / 2; ev, V = la.eigh(G); ev = np.clip(ev, 0, None); return (V * np.sqrt(ev)).T
nu_ = core.nu
S2S = [tuple(float(v) for v in s.split(',')) for s in os.environ.get('S2LIST', '20,30;10,20;5,10;3,6;2,4').split(';')]
UL = {}; GL = {}
def outops(s2a, s2b, Ub, Gb):
    msk = ((r >= s2a) & (r <= s2b)).astype(float); WS = W2 * msk
    g = 1.0 / (s2b - s2a); P = np.sqrt(np.sum(w[(r>=1)&(r<=s2b)&(r>=s2a)] * r[(r>=1)&(r<=s2b)&(r>=s2a)] * np.log(r[(r>=1)&(r<=s2b)&(r>=s2a)])))
    out = {}
    bms = [beta_m(m, s2a, s2b) for m in range(1, M + 1)]
    SK, SL = [], []
    for m in range(1, M + 1):
        ur = 1j * m * PB[0] / r[:, None]; ut = -PB[1]
        dur = 1j * m * (PB[1] / r[:, None] - PB[0] / r[:, None] ** 2); dut = -PB[2]
        a1_ = (1j * m * ur - ut) / r[:, None]; a2_ = (1j * m * ut + ur) / r[:, None]
        GK = sum((f.conj().T * WS) @ f for f in (dur, dut, a1_, a2_)); GLm = sum((f.conj().T * WS) @ f for f in (ur, ut))
        SK.append(sqrtpsd(2 * GK.real)); SL.append(sqrtpsd(2 * GLm.real))
    def coefs(bt):  # Necas form, 350 sec.2
        a1 = nu_ * g * P * (1 + 1 / bt); a0 = (Ub + nu_ / P) * g * P + g * P * (Ub + (s2b - s2a) * Gb / np.pi) / bt
        return a1, a0, g * P / bt
    bmin = min(bms)
    a1u, a0u, cdu = coefs(bmin)
    a1m = [coefs(bb)[0] for bb in bms]; a0m = [coefs(bb)[1] for bb in bms]
    if os.environ.get('PFREE'):   # 351 sec.3: pressure eliminated, <p grad chi, phi> = <(1-chi)(rho - L_w u), phi>, phi div-free
        UD = float(os.environ.get('UD', '1.5'))
        mD = ((r >= 1) & (r <= s2b)).astype(float); WD = W2 * mD
        DK, DL = [], []
        for m in range(1, M + 1):
            ur = 1j * m * PB[0] / r[:, None]; ut = -PB[1]
            dur = 1j * m * (PB[1] / r[:, None] - PB[0] / r[:, None] ** 2); dut = -PB[2]
            a1_ = (1j * m * ur - ut) / r[:, None]; a2_ = (1j * m * ut + ur) / r[:, None]
            DK.append(sqrtpsd(2 * sum((f.conj().T * WD) @ f for f in (dur, dut, a1_, a2_)).real))
            DL.append(sqrtpsd(2 * sum((f.conj().T * WD) @ f for f in (ur, ut)).real))
        c1 = 1 + g * P
        A_ = [nu_ * g * P, Ub * g * P + nu_ * g, nu_ * c1, 2 * UD * c1]
        Fs = [SK, SL, DK, DL]
        return dict(P=P, g=g, beta=bmin, bms=bms, pf=(A_, Fs), uni=(0, 0, c1), a1m=None, a0m=None, cdm=None)
    if os.environ.get('GLOBALOUT'):   # Y0-reading: plain N_A gain (global ||grad u||), no commutator
        return dict(P=P, g=g, beta=bmin, bms=bms, SK=UK, SL=[0 * F for F in SL], uni=(1.0, 0.0, 0.0), a1m=[1.0] * M, a0m=[0.0] * M, cdm=[0.0] * M)
    return dict(P=P, g=g, beta=bmin, bms=bms, SK=SK, SL=SL, uni=(a1u, a0u, cdu), a1m=a1m, a0m=a0m, cdm=[coefs(bb)[2] for bb in bms])
def gain(o, rowsel, permode):
    sel = [i for i, j in enumerate(rows) if rowsel[j]]
    if not sel: return 0.0
    LWs = []
    for i in range(M):   # dual norm of a functional vanishing off sel: sub-block of the FULL 2Re W^-1 (not W_sel^-1)
        Ai = AINV[i][np.ix_(sel, sel)]; Ai = (Ai + Ai.T) / 2
        LWs.append(la.cholesky(la.inv(Ai), lower=True))
    ns = len(sel); rs_ = rows[sel]
    def inj2(gg):
        bb = np.zeros(N)
        for i in range(M): bb[i * n + rs_] = LWs[i] @ gg[i * ns:(i + 1) * ns]
        return bb
    def injT2(bb): return np.concatenate([LWs[i].T @ bb[i * n + rs_] for i in range(M)])
    if 'pf' in o:
        A_, Fs = o['pf']; nb = len(Fs)
        def fw(y): return np.concatenate([np.concatenate([A_[k] * (Fs[k][i] @ y[i*n:(i+1)*n]) for i in range(M)]) for k in range(nb)])
        def bw(v):
            out = np.zeros(N); h = M * n
            for k in range(nb):
                for i in range(M): out[i*n:(i+1)*n] += A_[k] * (Fs[k][i].T @ v[k*h+i*n:k*h+(i+1)*n])
            return out
        op = sla.LinearOperator((nb * M * n, M * ns), matvec=lambda gg: fw(la.lu_solve(lu, inj2(np.ravel(gg)), check_finite=False)),
                                rmatvec=lambda v: injT2(la.lu_solve(lu, bw(np.ravel(v)), trans=1, check_finite=False)), dtype=float)
        return float(np.sqrt(nb) * sla.svds(op, k=1, tol=1e-6, return_singular_vectors=False)[0])
    if permode: A1 = o['a1m']; A0 = o['a0m']
    else: A1 = [o['uni'][0]] * M; A0 = [o['uni'][1]] * M
    def fw(y): return np.concatenate([np.concatenate([A1[i] * (o['SK'][i] @ y[i*n:(i+1)*n]) for i in range(M)]),
                                     np.concatenate([A0[i] * (o['SL'][i] @ y[i*n:(i+1)*n]) for i in range(M)])])
    def bw(v):
        out = np.zeros(N); h = M * n
        for i in range(M):
            out[i*n:(i+1)*n] += A1[i] * (o['SK'][i].T @ v[i*n:(i+1)*n]) + A0[i] * (o['SL'][i].T @ v[h+i*n:h+(i+1)*n])
        return out
    op = sla.LinearOperator((len(fw(np.zeros(N))), M * ns), matvec=lambda gg: fw(la.lu_solve(lu, inj2(np.ravel(gg)), check_finite=False)),
                            rmatvec=lambda v: injT2(la.lu_solve(lu, bw(np.ravel(v)), trans=1, check_finite=False)), dtype=float)
    return float(np.sqrt(2) * sla.svds(op, k=1, tol=1e-6, return_singular_vectors=False)[0])
groups = os.environ.get('GROUPS')
groups = [tuple(int(v) for v in s.split('-')) for s in groups.split(';')] if groups else [(e, e) for e in range(E)]
UGB = [tuple(float(v) for v in t.split(',')) for t in os.environ.get('UGB', '1.09,0.057;1.15,0.15;1.2,0.3;1.3,0.5;1.4,0.8').split(';')]
res = {}
for (s2a, s2b), (Ub, Gb) in zip(S2S, UGB):
    o = outops(s2a, s2b, Ub, Gb)
    allsel = np.zeros(n, bool); allsel[rows] = True
    Gall_u = gain(o, allsel, False); Gall_m = gain(o, allsel, True)
    print(f"[351] S2=[{s2a:g},{s2b:g}] P2={o['P']:.3f} g={o['g']:.3f} beta_min={o['beta']:.4f} beta_1..4={[round(v,4) for v in o['bms'][:4]]}"
          f"  G_global(uniform beta)={Gall_u:.4e} (+gP/beta {o['uni'][2]:.2f})  G_global(per-m beta)={Gall_m:.4e}", flush=True)
    rr = {}
    for (e0, e1) in groups:
        sel = np.zeros(n, bool); sel[(span[:, 1] >= e0) & (span[:, 0] <= e1)] = True   # every dof whose support meets the group
        Gj = gain(o, sel, True); rr[f"{e0}-{e1}"] = Gj
        print(f"[351]    input elems {e0}-{e1} r[{b.elems[e0][0]:.3g},{b.elems[e1][1]:.3g}]  G_j(per-m beta) = {Gj:.4e}", flush=True)
    res[f"{s2a:g},{s2b:g}"] = dict(P=o['P'], beta=o['beta'], bms=o['bms'][:6], G_uni=Gall_u, G_m=Gall_m, Gj=rr, cd=o['uni'][2])
json.dump(res, open(os.environ.get('OUT', 'loc351.json'), 'w'), indent=1)
print(f"[351] done [{time.time()-t0:.1f}s]")

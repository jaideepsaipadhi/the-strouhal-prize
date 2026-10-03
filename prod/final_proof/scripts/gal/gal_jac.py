"""gal_jac.py -- exact Jacobian ACTION of the gal_core Galerkin residual, the bordered
(phase) system, Lemma B kernel fill (70_BORDER_CORE sec.2), FD/bilinearity checks, and
the time-mean-linearised per-k blocks for the preconditioner.

Consistency by construction.  gal_core.Core.momentum is
    F_r = ikOm u_r + nu (im/r) z - z*U_th,   F_th = ikOm u_th - nu z' + z*U_r
with U = u + u_base and * = gf.product (exact, truncated to K, M).  R is QUADRATIC in c
(affine in Om), so the exact derivative is
    dF_r = ikOm du_r + nu(im/r)dz - (z*dU_th + dz*U_th) + ik dOm u_r      (same for th)
i.e. "sum of two products with one argument fixed" through the SAME gf.product, the SAME
Core.fields / base_fields / test_fields and the SAME quadrature/einsum as Core.residual.
Trace rows (gal_bc.boundary_rows or the gal_core stand-in) are handled as an affine map
hook(dc, dR) - hook(0, 0)  [exact for any hook affine jointly in (c, R)].
Since R is quadratic, the central difference (R(c+h v)-R(c-h v))/2h equals J v up to
rounding for ANY h: this is the (stronger) replacement for a complex-step check (a true
complex step is not available: gf.product(real=True) and gf.pack take Re/Im).

Layouts.
  * packed (gal_newton):  x = [gf.pack(c,-1).ravel(), Om],  v likewise; output
    [gf.pack(dR,-1).ravel(), dphase]  -- jac_action(x, v, size).
  * arrays:  jac_array(core, c, Om, dc, dOm, real=True)  (2K+1, 2M+1, n) as gal_fourier.
    real=False gives the complex-linear (holomorphic) extension, used for the k-blocks.
  * gal_pc State layout: st.c complex (nk=K+1, nm=2M+1, nj=n), harmonics k=0..K,
    in-block index i = (m+M)*nj + j (m-major, m=-M..M).  See State / time_mean_block /
    coupling_block / border / jac_action(st, v).
"""
import numpy as np
import scipy.sparse as sp
import gal_fourier as gf
import gal_core as gc

TWO_PI = gc.TWO_PI
# Mirrors Core.momentum: True iff gal_core's zeta in zeta*U includes the base-flow vorticity.
# (As of 2026-09-27 it does NOT.)  Flip together with gal_core; test_jac FD/blocks will confirm.
BASE_VORTICITY = True   # integration: gal_core now uses the TOTAL vorticity


# ================================================================ enrichment (ENRICH_SPEC v90, piece P5)
# Off (basis.n_enr == 0 / absent): every code path below is the pre-v90 one, bit-identical.
# On: test functions of row (k, m, i) are conj(phi_{k,i}) (Core.test_fields(r, k)), input columns of
# harmonic kp use phi_{kp,j} (basis.eval(r, d, kp)); k = 0 enrichment rows/cols are the identity.
# ================================================================ two-zone split (ZONE_SPEC v93, piece P5)
# Off (core.zone is None / absent): no new code path.  On: dense arrays with inactive entries == 0; the
# apply is the dense apply restricted to act (inputs masked, outputs masked), packing via ZoneLayout.
def _zone(core):
    return getattr(core, "zone", None)


def _zmask(core, a):
    """Zero inactive (m, j) entries of a (2K+1, 2M_out+1, n) array (zone on); identity otherwise."""
    z = _zone(core)
    return a if z is None else a * np.asarray(z.act, bool)[None]


def _enr(core):
    b = core.basis
    return int(getattr(b, "n_enr", 0) or 0) > 0 and getattr(b, "enr_slice", None) is not None


def _enr_sl(core):
    return core.basis.enr_slice


def _beval(core, r, d, k):
    return core.basis.eval(r, d, k) if _enr(core) else core.basis.eval(r, d)


def _tests_k(core, r):
    """Stacked per-harmonic test fields (2K+1, 2M+1, nr, n) for k = -K..K (enriched only)."""
    T = [core.test_fields(r, int(k)) for k in gf.kvec(core.K)]
    return np.stack([t[0] for t in T]), np.stack([t[1] for t in T])


def _accum(core, out, Fr, Ft, r, w):
    """out += <F, A y> over one quadrature chunk (per-k tests iff enriched)."""
    W = (TWO_PI * w * r)[None, None, :]
    if not _enr(core):
        Ar, At = core.test_fields(r)
        out += np.einsum("kmq,mqj->kmj", Fr * W, Ar.conj(), optimize=True)
        out += np.einsum("kmq,mqj->kmj", Ft * W, At.conj(), optimize=True)
        return
    Ar, At = _tests_k(core, r)
    out += np.einsum("kmq,kmqj->kmj", Fr * W, Ar.conj(), optimize=True)
    out += np.einsum("kmq,kmqj->kmj", Ft * W, At.conj(), optimize=True)


def _k0_identity(core, out, dc):
    """k = 0 inactive enrichment slots: R[0,:,enr] = c[0,:,enr]  =>  dR[0,:,enr] = dc[0,:,enr]."""
    if _enr(core):
        sl = _enr_sl(core)
        out[core.K][:, sl] = dc[core.K][:, sl]
    return out


# ================================================================ core linearisation
def _lin_momentum(core, c, Om, dc, dOm, r, real=True, base=True):
    """dF_r, dF_th at radii r (the linearisation of Core.momentum)."""
    K, M = core.K, core.M
    ur, ut, z, _ = core.fields(c, r)
    if base:
        br, bt, bz, _ = core.base_fields(r)
        ur, ut = ur + br, ut + bt
        if BASE_VORTICITY:
            z = z + bz
    dur, dut, dz, dz1 = core.fields(dc, r)
    kv = 1j * gf.kvec(K)[:, None, None]
    m = core.mv[None, :, None]
    ri = (1 / r)[None, None, :]
    P = lambda a, b: gf.product(a, b, K, M, real=real)
    dFr = Om * kv * dur + core.nu * 1j * m * dz * ri - (P(z, dut) + P(dz, ut))
    dFt = Om * kv * dut - core.nu * dz1 + (P(z, dur) + P(dz, ur))
    if dOm != 0:
        pur, put, _, _ = core.fields(c, r)          # perturbation velocity only (d_tau base = 0)
        dFr = dFr + dOm * kv * pur
        dFt = dFt + dOm * kv * put
    return dFr, dFt


def _hook(core):
    h = getattr(gc._bc, "boundary_rows", None) if gc._bc is not None else None
    return h or gc._standin_boundary_rows


def _is_galbc(core):
    return gc._bc is not None and _hook(core) is getattr(gc._bc, "boundary_rows", None)


def _rows_use_omega():
    """True iff gal_core.Core.residual hands the unknown Omega to the trace-row hook
    (via core.Omega_current); then the hook rows depend on Omega and J gets a dOm term."""
    import inspect
    try:
        return "Omega_current" in inspect.getsource(gc.Core.residual)
    except Exception:
        return False


class _OmegaCtx:
    """Set core.Omega_current = Om during hook calls iff gal_core does so itself."""
    def __init__(self, core, Om):
        self.core, self.Om, self.on = core, Om, _rows_use_omega()

    def __enter__(self):
        if self.on:
            self.old = getattr(self.core, "Omega_current", None)
            self.core.Omega_current = self.Om

    def __exit__(self, *a):
        if self.on:
            self.core.Omega_current = self.old


def _apply_rows_lin(core, dc, dR, complex_ext=False):
    """Linear part of the trace-row hook: hook(dc, dR) - hook(0, 0).
    complex_ext=True: complex-linear extension (for real=False / k-blocks).  gal_bc's hook
    takes D = Re F(c) (F complex-linear, real on Hermitian c); its extension is F itself:
      L_C(z) = (L(z) - i L(iz))/2 + (F(z_0)/2) U_D     (U_D = dRows/dD, k = 0 only)."""
    h = _hook(core)
    z0 = np.zeros_like(dR)
    const = h(core, z0.copy(), z0.copy())
    L = lambda a, b: h(core, a.copy(), b.copy()) - const
    if not complex_ext:
        return L(dc, dR)
    out = 0.5 * (L(dc, dR) - 1j * L(1j * dc, 1j * dR))
    if _is_galbc(core):
        U, V = gc._bc.bordered_k0(core)
        K = core.K
        out[K] += 0.5 * np.sum(V * dc[K]) * U
    return out


def _rows_dOmega(core, c, R0, Om, h=1e-6):
    """d/dOm of the hook rows at fixed (c, R) (central FD; only if _rows_use_omega())."""
    hk = _hook(core)
    old = getattr(core, "Omega_current", None)
    try:
        core.Omega_current = Om + h; a = hk(core, c.copy(), R0.copy())
        core.Omega_current = Om - h; b = hk(core, c.copy(), R0.copy())
    finally:
        core.Omega_current = old
    return (a - b) / (2 * h)


def jac_array(core, c, Om, dc, dOm=0.0, real=True, bc_rows=None, base=True):
    """dR = J(c,Om)[dc, dOm] as a (2K+1, 2M+1, n) array (same path as Core.residual)."""
    K, M, n = core.K, core.M, core.n
    dc = np.asarray(dc, complex)
    zon = _zone(core) is not None
    if zon:
        dc = _zmask(core, dc)
    out = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
    rq, wq = core.rq, core.wq
    for s in range(0, len(rq), core.chunk):
        r, w = rq[s:s + core.chunk], wq[s:s + core.chunk]
        dFr, dFt = _lin_momentum(core, c, Om, dc, dOm, r, real=real, base=base and core.base)
        _accum(core, out, dFr, dFt, r, w)
    _k0_identity(core, out, dc)
    use = core.use_bc_rows if bc_rows is None else bc_rows
    if use:
        with _OmegaCtx(core, Om):
            out = _apply_rows_lin(core, dc, out, complex_ext=not real)
        if dOm != 0 and _rows_use_omega():
            out += dOm * _rows_dOmega(core, c, np.zeros_like(out), Om)
    return _zmask(core, out) if zon else out


def _domega(core, c, real=True, Om=None):
    K, M, n = core.K, core.M, core.n
    out = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
    kv = 1j * gf.kvec(K)[:, None, None]
    for s in range(0, len(core.rq), core.chunk):
        r, w = core.rq[s:s + core.chunk], core.wq[s:s + core.chunk]
        pur, put, _, _ = core.fields(c, r)
        _accum(core, out, kv * pur, kv * put, r, w)
    if core.use_bc_rows:
        with _OmegaCtx(core, Om):
            out = _apply_rows_lin(core, np.zeros_like(c), out, complex_ext=not real)
        if _rows_use_omega():
            assert Om is not None, "hook rows depend on Omega: pass Om"
            out += _rows_dOmega(core, c, np.zeros_like(out), Om)
    return _zmask(core, out) if _zone(core) is not None else out


dR_dOmega = _domega  # Omega column u = dR/dOm = <ik u, A y> (the d_tau term)


# ================================================================ packed (gal_newton) layer
def _ctx(x, size):
    C = gc._core_for(size)
    c, Om = gc.unpack_x(x, size)
    return C, c, Om


def _phase_lin(C, dc, size):
    ref = gc.PHASE_REF.get(gc.size_str(size))
    return gc.phase_row(dc, ref, C.K) if ref is not None else 0.0


def jac_action(x, v, size=None):
    """Packed:  jac_action(x, v, size) -> J(x) v  (field rows + phase row), real.
    gal_pc layout: jac_action(st: State, v) -> complex-linear block operator (see State)."""
    if isinstance(x, State):
        return _state_action(x, v)
    C, c, Om = _ctx(x, size)
    z = _zone(C)
    if z is not None:                                   # ZONE_SPEC sec.2 packing (ZoneLayout)
        dc = z.unpack(np.asarray(v[:-1]))
        dR = jac_array(C, c, Om, dc, float(v[-1]))
        return np.concatenate([np.asarray(z.pack(dR)).ravel().real, [_phase_lin(C, dc, size)]])
    dc = gf.unpack(np.asarray(v[:-1]).reshape(-1, C.n), C.K, C.M, -1)
    dR = jac_array(C, c, Om, dc, float(v[-1]))
    return np.concatenate([gf.pack(dR, -1).ravel().real, [_phase_lin(C, dc, size)]])


def pack_adjoint(a, parity=-1):
    """g with  Re<a, unpack(y)> = g . y  for all packed y (adjoint of unpack in the
    real inner product Re sum conj(a) c).  Multiplicities 1/2/2/4 per orbit type."""
    K, M = gf.dims(a)
    a_s = gf.P_S(gf.make_real(a), parity)
    lay = gf.fixS_layout(K, M, parity)
    g = gf.pack(a_s, parity).real.astype(float)
    w = np.concatenate([np.ones(int(lay['k0m0'])), 2 * np.ones(M),
                        2 * np.ones(2 * len(lay['m0'])), 4 * np.ones(2 * K * M)])
    return g * w.reshape((-1,) + (1,) * (g.ndim - 1))


def border(x, size=None):
    """Packed: (u, phi) with u = dR/dOm (packed field rows), phi = gradient of the phase row
    (phi . v_field = dphase).  gal_pc layout: border(st) -> (b, p) complex (see State)."""
    if isinstance(x, State):
        return _state_border(x)
    C, c, Om = _ctx(x, size)
    u = gf.pack(_domega(C, c, Om=Om), -1).ravel().real
    ref = gc.PHASE_REF.get(gc.size_str(size))
    if ref is None:
        phi = np.zeros_like(u)
    else:  # phase = Im sum conj(ref_1) c_1 = Re sum conj(i ref_1) c_1
        a = np.zeros_like(c)
        a[C.K + 1] = 1j * ref[C.K + 1]
        phi = pack_adjoint(a, -1).ravel()
    return u, phi


def field_action(x, v_field, size):
    """A v : field block only (dOm = 0, no phase row)."""
    C, c, Om = _ctx(x, size)
    dc = gf.unpack(np.asarray(v_field).reshape(-1, C.n), C.K, C.M, -1)
    return gf.pack(jac_array(C, c, Om, dc, 0.0), -1).ravel().real


def filled_action(x, v_field, size, u=None, phi=None):
    """Lemma B kernel fill:  A_hat v = A v + u (phi . v)."""
    if u is None:
        u, phi = border(x, size)
    return field_action(x, v_field, size) + u * float(phi @ v_field)


# ================================================================ Lemma B (70 sec.2), one border
def lemmaB_parts(Psolve, u, phi, C=0.0):
    """W = P u, S_hat = C - phi.W  (scalar; the fill column is the Omega column, the fill
    row the phase row; at an exact orbit with phi.t = 1, S_hat = -1)."""
    W = Psolve(u)
    return W, C - float(phi @ W)


def lemmaB_apply(Psolve, u, phi, rhs, parts=None, C=0.0):
    """Apply  calA(P) = [[P + W S^-1 phi^T P, -W S^-1], [-S^-1 phi^T P, S^-1 + 1]]  to
    rhs = [f; g] (g = phase-row rhs).  Exactly M^{-1} for M = [[A,u],[phi^T,C]] when
    P = A_hat^{-1} = (A + u phi^T)^{-1} and C e_Om = 0, e_phi^T C = 0 (C = 0 here)."""
    W, S = parts if parts is not None else lemmaB_parts(Psolve, u, phi, C)
    f, g = rhs[:-1], rhs[-1]
    Pf = Psolve(f)
    t = float(phi @ Pf)
    xf = Pf + W * (t / S) - W * (g / S)
    xb = -t / S + (1.0 / S + 1.0) * g
    return np.concatenate([xf, [xb]])


def bordered_action(x, v, size):
    """M v with M = [[A, u], [phi^T, 0]] (identical to jac_action on packed vectors)."""
    return jac_action(x, v, size)


# ================================================================ checks
def fd_check(x, v, size, h=1e-3, resid=None):
    """Relative ||(R(x+hv)-R(x-hv))/2h - J v|| / ||J v||  (exact up to rounding, R quadratic)."""
    Rf = resid or (lambda y: gc.residual(y, size))
    fd = (Rf(x + h * v) - Rf(x - h * v)) / (2 * h)
    Jv = jac_action(x, v, size)
    return np.linalg.norm(fd - Jv) / max(np.linalg.norm(Jv), 1e-300)


def quad_check(x, v, size, ts=(0.5, 1.0, 2.0)):
    """Taylor remainder (R(x+tv)-R(x)-tJv)/t^2 must be independent of t (quadratic)."""
    R0 = gc.residual(x, size)
    Jv = jac_action(x, v, size)
    q = [(gc.residual(x + t * v, size) - R0 - t * Jv) / t ** 2 for t in ts]
    return max(np.linalg.norm(qi - q[0]) for qi in q) / max(np.linalg.norm(q[0]), 1e-300)


# ================================================================ time-mean k-blocks
def _probe_R(core, Om):
    """R-dependence of the hook's trace rows, assumed local in (k,m) (verified):
    rows_t[k,m] <- sum_j TR[m,t,j] R[k,m,j] + (c-part).  Returns (ti, TR (2M+1, nt, n))."""
    K, M, n = core.K, core.M, core.n
    ti = np.asarray(core.basis.trace_idx)
    sh = (2 * K + 1, 2 * M + 1, n)
    Z = np.zeros(sh, complex)
    TR = np.zeros((2 * M + 1, len(ti), n), complex)
    with _OmegaCtx(core, Om):
        for j in range(n):
            E = Z.copy(); E[:, :, j] = 1
            TR[:, :, j] = _apply_rows_lin(core, Z.copy(), E)[K][:, ti]
        rng = np.random.default_rng(7)
        b = rng.standard_normal(sh) + 1j * rng.standard_normal(sh)
        got = _apply_rows_lin(core, Z.copy(), b)
    pred = b.copy()
    pred[:, :, ti] = np.einsum("mtj,kmj->kmt", TR, b)
    assert np.allclose(got, pred, atol=1e-12 * (1 + np.abs(pred).max())), \
        "trace-row hook: R-dependence not local in (k,m); blocks cannot be formed"
    return ti, TR


def _trace_rows_c(core, Om, k, kp, bm):
    """c-part of the trace rows for block (k, kp): dict {(m_out, m_in): (nt, n)}.
    gal_bc: structured (Closure.dense_blocks at the hook's Omega + drag border at k = 0);
    otherwise generic column probing (small sizes), assuming rows_k depend on c_k only."""
    K, M, n = core.K, core.M, core.n
    nm = 2 * M + 1
    ti = np.asarray(core.basis.trace_idx)
    out = {}
    if k != kp:
        return out
    if _is_galbc(core):
        bc = gc._bc
        Omh = getattr(core, "Omega_current", None) if not _rows_use_omega() else Om
        if Omh is None:
            Omh = Om                                     # v97: PC build runs before any residual call -> use the given Om (as gal_pc does)
        if Omh is None:                                  # mirrors gal_bc.boundary_rows: no silent default
            raise ValueError("gal_jac._trace_rows_c: Omega not given and core.Omega_current unset")
        Omh = float(Omh)
        b = core.basis
        cl = bc.closure_for(M, b.nodes[-1], 2.0 / core.nu)
        Ad, Bd = cl.dense_blocks(k, Omh)
        E = np.stack([b.eval(np.array([b.nodes[-1]]), d)[0] for d in range(4)], 0)   # (4, n)
        GA = np.einsum("dab,dj->abj", np.array(Ad), E)          # (nm, nm, n)
        GB = np.einsum("dab,dj->abj", np.array(Bd), E)
        if k == 0:
            U, V = bc.bordered_k0(core)
            GA = GA + U[:, ti[0]][:, None, None] * V[None, :, :]
        GA[M] = 0          # m = 0: flux dof keeps its Galerkin row (gal_bc.boundary_rows, BASIS_SPEC sec.3)
        for mo in range(nm):
            for mi in range(nm):
                if abs(mo - mi) > bm:
                    continue
                blk = np.zeros((len(ti), n), complex)
                blk[0], blk[1] = GA[mo, mi], GB[mo, mi]
                if np.any(blk):
                    out[(mo, mi)] = blk
        return out
    sh = (2 * K + 1, nm, n)
    Z = np.zeros(sh, complex)
    with _OmegaCtx(core, Om):
        for mi in range(nm):
            for j in range(n):
                E = Z.copy(); E[:, mi, j] = 1
                col = _apply_rows_lin(core, E, Z.copy(), complex_ext=True)[K + k][:, ti]   # (nm, nt)
                for mo in np.nonzero(np.any(col != 0, axis=1))[0]:
                    if abs(mo - mi) <= bm:
                        out.setdefault((mo, mi), np.zeros((len(ti), n), complex))[:, j] = col[mo]
    return out


def _modes_of(core, c, q, r, base):
    """Fields (u_r, u_th, zeta) of harmonic q of c (+ base if requested), shape (2M+1, nr)."""
    K = core.K
    cq = np.zeros_like(c)
    iq = K + q if _enr(core) else K       # enriched: harmonic q must be evaluated with phi_q
    cq[iq] = c[K + q]
    ur, ut, z, _ = core.fields(cq, r)
    if base:
        br, bt, bz, _ = core.base_fields(r)
        ur, ut = ur + br, ut + bt
        if BASE_VORTICITY:
            z = z + bz
    if iq != K:
        return ur[iq], ut[iq], z[iq]          # q != 0: no base (base only enters q = 0)
    return ur[K], ut[K], z[K]


def block(core, c, Om, k, kp, bm=None, compact=False):
    """compact=True (ZONE_SPEC sec.4): returns {(m, dm): ndarray (n_m, n_{m+dm})}, rows act[m] (output mode m),
    cols act[m+dm] (input mode), m, m+dm in -M..M, |dm| <= bm; never forms the (2M+1, n, n) dense block.
    Works zone on or off (off: n_m = n).  Default (compact=False) is unchanged.
    Complex-linear block dR_k / dc_kp (k, kp in -K..K) of J(c,Om) (real=False extension),
    as a csc matrix ((2M+1)n)^2, index (m+M)*n + j.  The mean field entering is harmonic
    q = k - kp of c (+ the base flow when q = 0); m-coupling |m - m'| <= bm (None: all).
    time_mean_block(k) = block(k, k) evaluated about the time average (c_0 + base)."""
    if compact:
        return _block_compact(core, c, Om, k, kp, bm)
    K, M, n = core.K, core.M, core.n
    q = k - kp
    nm = 2 * M + 1
    bm = 2 * M if bm is None else min(int(bm), 2 * M)
    mv = core.mv
    b = core.basis
    diag = (q == 0)
    blocks = {d: np.zeros((nm, n, n), complex) for d in range(-bm, bm + 1)}  # [m] rows i, cols j
    if abs(q) <= K:
        for s in range(0, len(core.rq), core.chunk):
            r, w = core.rq[s:s + core.chunk], core.wq[s:s + core.chunk]
            ri = 1 / r
            Ur, Ut, Z = _modes_of(core, c, q, r, base=diag and core.base)
            Ar, At = core.test_fields(r, k) if _enr(core) else core.test_fields(r)   # (nm, nr, n)
            ArW = Ar.conj() * (TWO_PI * w * r)[None, :, None]
            AtW = At.conj() * (TWO_PI * w * r)[None, :, None]
            P0, P1, P2, P3 = (_beval(core, r, dd, kp) for dd in range(4))   # (nr, n), harmonic kp
            m_ = mv[:, None, None]
            dur = 1j * m_ * P0[None] * ri[None, :, None]           # per input m'
            dut = -P1[None].repeat(nm, 0)
            dz = -(P2[None] + P1[None] * ri[None, :, None] - m_ ** 2 * P0[None] * ri[None, :, None] ** 2)
            dz1 = -(P3[None] + P2[None] * ri[None, :, None] - P1[None] * ri[None, :, None] ** 2
                    - m_ ** 2 * P1[None] * ri[None, :, None] ** 2 + 2 * m_ ** 2 * P0[None] * ri[None, :, None] ** 3)
            for d in range(-bm, bm + 1):
                if abs(d) > 2 * M:
                    continue
                # output m = m' + d, both in [-M, M]
                lo, hi = max(-M, -M + d), min(M, M + d)
                if lo > hi:
                    continue
                mo = np.arange(lo, hi + 1) + M          # output index
                mi = mo - d                              # input index
                a = d + M                                # mean-field mode d index
                if not (0 <= a < nm):
                    continue
                zd, Urd, Utd = Z[a][None, :, None], Ur[a][None, :, None], Ut[a][None, :, None]
                gr = -(zd * dut[mi] + dz[mi] * Utd)
                gt = zd * dur[mi] + dz[mi] * Urd
                if diag and d == 0:
                    kk = 1j * k * Om
                    gr = gr + kk * dur[mi] + core.nu * 1j * mv[mo][:, None, None] * dz[mi] * ri[None, :, None]
                    gt = gt + kk * dut[mi] - core.nu * dz1[mi]
                blocks[d][mo] += np.einsum("mqi,mqj->mij", ArW[mo], gr, optimize=True) + \
                    np.einsum("mqi,mqj->mij", AtW[mo], gt, optimize=True)
    # assemble; trace rows: rows_t = TR (Galerkin rows) + c-part
    rows, cols, vals = [], [], []
    use_rows = core.use_bc_rows
    if use_rows:
        ti, TR = _probe_R(core, Om)
        Tc = _trace_rows_c(core, Om, k, kp, bm)
    I, Jx = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    done = set()
    k0id = _enr(core) and k == 0 and kp == 0
    sl0 = _enr_sl(core) if k0id else None
    for d, B in blocks.items():
        for mo in range(nm):
            mi = mo - d
            if not (0 <= mi < nm):
                continue
            Bm = B[mo]
            if k0id and d == 0:
                Bm = Bm.copy(); Bm[sl0] = 0; Bm[sl0, sl0] = np.eye(n)[sl0, sl0]
            if use_rows:
                Bm = Bm.copy()
                Bm[ti] = TR[mo] @ B[mo]
                if (mo, mi) in Tc:
                    Bm[ti] += Tc[(mo, mi)]
                    done.add((mo, mi))
            nz = Bm != 0
            rows.append(mo * n + I[nz]); cols.append(mi * n + Jx[nz]); vals.append(Bm[nz])
    if use_rows:
        for (mo, mi), T in Tc.items():
            if (mo, mi) in done:
                continue
            Bm = np.zeros((n, n), complex); Bm[ti] = T
            nz = Bm != 0
            rows.append(mo * n + I[nz]); cols.append(mi * n + Jx[nz]); vals.append(Bm[nz])
    N = nm * n
    if not rows:
        return sp.csc_matrix((N, N), dtype=complex)
    return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))


def _act_idx(core):
    """Per-m active radial indices (list over m = -M..M, index m+M)."""
    z = _zone(core)
    if z is None:
        a = np.arange(core.n)
        return [a] * (2 * core.M + 1)
    act = np.asarray(z.act, bool)
    return [np.nonzero(act[i])[0] for i in range(act.shape[0])]


def _block_compact(core, c, Om, k, kp, bm=None, slab=16):
    """Compact per-m blocks; same quadrature/einsum as block(), streamed in output-m slabs of <= slab.
    Accumulated rows: act[m] plus any extra Galerkin rows the trace-row map TR[m] combines (exact
    whatever the hook's row support); restricted to act[m] at the end."""
    K, M, n = core.K, core.M, core.n
    q = k - kp
    nm = 2 * M + 1
    bm = 2 * M if bm is None else min(int(bm), 2 * M)
    mv = core.mv
    diag = (q == 0)
    A = _act_idx(core)
    use_rows = core.use_bc_rows
    if use_rows:
        ti, TR = _probe_R(core, Om)
        Tc = _trace_rows_c(core, Om, k, kp, bm)
    rowsel = []
    for mo in range(nm):
        rs = A[mo]
        if use_rows:
            ex = np.nonzero(np.any(TR[mo] != 0, axis=0))[0]
            rs = np.union1d(rs, ex)
        rowsel.append(rs)
    acc = {}                                              # (mo, d) -> (len(rowsel[mo]), n_mi)
    if abs(q) <= K:
        for s in range(0, len(core.rq), core.chunk):
            r, w = core.rq[s:s + core.chunk], core.wq[s:s + core.chunk]
            ri = 1 / r
            Ur, Ut, Z = _modes_of(core, c, q, r, base=diag and core.base)
            Ar, At = core.test_fields(r, k) if _enr(core) else core.test_fields(r)
            wr = (TWO_PI * w * r)[:, None]
            P0, P1, P2, P3 = (_beval(core, r, dd, kp) for dd in range(4))
            for mo in range(nm):
                m = mv[mo]
                rs = rowsel[mo]
                ArW = Ar[mo][:, rs].conj() * wr; AtW = At[mo][:, rs].conj() * wr
                for d in range(-bm, bm + 1):
                    mi = mo - d
                    if not (0 <= mi < nm):
                        continue
                    a = d + M
                    if not (0 <= a < nm):
                        continue
                    cs = A[mi]
                    if len(cs) == 0 or len(rs) == 0:
                        continue
                    mp = mv[mi]
                    p0, p1, p2, p3 = P0[:, cs], P1[:, cs], P2[:, cs], P3[:, cs]
                    rc = ri[:, None]
                    dur = 1j * mp * p0 * rc
                    dut = -p1
                    dz = -(p2 + p1 * rc - mp ** 2 * p0 * rc ** 2)
                    zd, Urd, Utd = Z[a][:, None], Ur[a][:, None], Ut[a][:, None]
                    gr = -(zd * dut + dz * Utd)
                    gt = zd * dur + dz * Urd
                    if diag and d == 0:
                        dz1 = -(p3 + p2 * rc - p1 * rc ** 2 - mp ** 2 * p1 * rc ** 2 + 2 * mp ** 2 * p0 * rc ** 3)
                        kk = 1j * k * Om
                        gr = gr + kk * dur + core.nu * 1j * m * dz * rc
                        gt = gt + kk * dut - core.nu * dz1
                    blk = ArW.T @ gr + AtW.T @ gt
                    key = (mo, d)
                    if key in acc:
                        acc[key] += blk
                    else:
                        acc[key] = blk
    k0id = _enr(core) and k == 0 and kp == 0
    out = {}
    keys = set(acc)
    if use_rows:
        keys |= {(mo, mo - mi) for (mo, mi) in Tc}
    for (mo, d) in sorted(keys):
        mi = mo - d
        rs, cs, ra = rowsel[mo], A[mi], A[mo]
        B = acc.get((mo, d))
        if B is None:
            B = np.zeros((len(rs), len(cs)), complex)
        if k0id and d == 0:
            sl = np.arange(n)[_enr_sl(core)]
            B = B.copy()
            pr = np.isin(rs, sl); B[pr] = 0
            for t, j in enumerate(rs):
                if j in sl:
                    hit = np.nonzero(cs == j)[0]
                    if len(hit):
                        B[t, hit[0]] = 1
        if use_rows:
            B = B.copy()
            full = np.zeros((n, len(cs)), complex); full[rs] = B
            tr = TR[mo] @ full
            if (mo, mi) in Tc:
                tr = tr + Tc[(mo, mi)][:, cs]
            full[ti] = tr
            B = full[rs]
        B = B[np.searchsorted(rs, ra)]
        out[(int(mv[mo]), int(-d))] = B
    return out


def compact_to_csc(core, blocks):
    """Assemble compact blocks into the compact-index csc (m-major over active (m, j)); for tests / PC."""
    A = _act_idx(core); M = core.M
    off = np.concatenate([[0], np.cumsum([len(a) for a in A])])
    rows, cols, vals = [], [], []
    for (m, dm), B in blocks.items():
        if B.size == 0:
            continue
        I, Jx = np.nonzero(B)
        rows.append(off[m + M] + I); cols.append(off[m + dm + M] + Jx); vals.append(B[I, Jx])
    N = int(off[-1])
    if not rows:
        return sp.csc_matrix((N, N), dtype=complex)
    return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))


def time_mean_c(c):
    """Time average: keep harmonic k = 0 only."""
    K, _ = gf.dims(c)
    cm = np.zeros_like(c)
    cm[K] = c[K]
    return cm


def time_mean_blocks(core, c, Om, ks=None, bm=None):
    """{k: csc} Jacobian about the time-averaged field (c_0 + base), block-diagonal in k:
    exactly jac_array(core, time_mean_c(c), Om, dc, real=False) restricted to harmonic k."""
    ks = range(core.K + 1) if ks is None else ks
    return {k: block(core, c, Om, k, k, bm) for k in ks}


# ================================================================ gal_pc adapter (State layout)
class State:
    """gal_pc-facing state.  State(K=, M=, nj=) builds a synthetic small core+iterate
    (tests; nj must be reachable as RadialBasis(E, p).n), or State.from_x(x, size)."""

    def __init__(self, K=None, M=None, nj=None, seed=0, amp=0.3, Omega=0.8, core=None, c=None):
        if core is None:
            E, p = _basis_for(nj)
            from gal_basis import RadialBasis, uniform_geometric
            core = gc.Core(RadialBasis(uniform_geometric(E), p), K, M)
        self.core = core
        self.K, self.M = core.K, core.M
        self.nk, self.nm, self.nj = core.K + 1, 2 * core.M + 1, core.n
        if c is None:
            rng = np.random.default_rng(seed)
            sh = (2 * self.K + 1, self.nm, self.nj)
            dec = np.exp(-0.6 * np.abs(gf.kvec(self.K)))[:, None, None] * \
                np.exp(-0.4 * np.abs(gf.mvec(self.M)))[None, :, None]
            c = gf.P_S(gf.make_real(amp * dec * (rng.standard_normal(sh) + 1j * rng.standard_normal(sh))))
        self.c_full = c
        self.Omega = Omega
        self.c = c[self.K:].copy()                     # (nk, nm, nj), k = 0..K
        ref = gc.phase_ref(c, self.K)
        self.phase_w = np.zeros_like(self.c); self.phase_w[1] = ref[self.K + 1]

    @classmethod
    def from_x(cls, x, size):
        C, c, Om = _ctx(x, size)
        return cls(core=C, c=c, Omega=Om)


def _basis_for(nj):
    for p in range(5, 30):
        for E in range(1, 60):
            if 3 * (E + 1) - 2 + E * (p - 5) == nj:
                return E, p
    raise ValueError(f"no RadialBasis with n = {nj}")


def time_mean_block(st, k, bm=None):
    """dR_k/dc_k about the time average (c_0 + base), k = 0..K; csc ((2M+1)nj)^2."""
    return block(st.core, st.c_full, st.Omega, k, k, bm)


def coupling_block(st, k, kp, bm=None):
    """dR_k/dc_kp (k != kp) from base harmonic k - kp (complex-linear extension)."""
    return block(st.core, st.c_full, st.Omega, k, kp, bm)


def _state_border(st):
    """(b, p): b = dR/dOm on k = 0..K (flattened); p with phase ~ Im(p . dc) on k = 1
    (p . dc is the complex-linear surrogate used by gal_pc)."""
    if getattr(st, "_b", None) is None:   # cached (state is immutable by convention)
        st._b = _domega(st.core, st.c_full, real=False, Om=st.Omega)[st.K:].ravel()
    b = st._b
    p = np.conj(st.phase_w).ravel()
    return b, p


def _state_action(st, v):
    """Complex-linear J on the k >= 0 layout: dc[k<0] = 0, output rows k >= 0, i.e.
    y_k = sum_{kp>=0} block(k, kp) v_kp  (full coupling, NOT time-mean); last row p . v."""
    C, K = st.core, st.K
    dc = np.zeros_like(st.c_full)
    dc[K:] = np.asarray(v[:-1]).reshape(st.nk, st.nm, st.nj)
    dR = jac_array(C, st.c_full, st.Omega, dc, 0.0, real=False)
    b, p = _state_border(st)
    out = np.empty(len(v), complex)
    out[:-1] = dR[K:].ravel() + b * v[-1]
    out[-1] = p @ v[:-1]
    return out

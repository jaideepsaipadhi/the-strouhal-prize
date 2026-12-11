"""837: transpose of the gal Jacobian bulk (fields -> lin momentum -> accum), hand adjoint reusing gal primitives."""
import os, numpy as np
import gal_core as gc, gal_jac as GJ, gal_fourier as gf

def _base(core, c, r):
    """Background fields used by _lin_momentum at radii r: (ur, ut, z, ML) in the band actually multiplied."""
    K, M = core.K, core.M
    Lf = core.lift_fields(r) if GJ._EXACT_LIFT[0] else None
    if Lf is not None:
        lr, lt, lz, lz1, ML = Lf
        up = lambda a: gf.resize(a, K, ML)
        urp, utp, zp, _ = core.fields(c, r); br, bt, bz, _ = core.base_fields(r)
        return up(urp + br) + lr, up(utp + bt) + lt, up(zp + bz) + lz, ML
    ur, ut, z, _ = core.fields(c, r)
    br, bt, bz, _ = core.bg_fields(r); ur, ut = ur + br, ut + bt
    if GJ.BASE_VORTICITY: z = z + bz
    return ur, ut, z, M

def bulkT(core, c, Om, W):
    """Adjoint (real inner product Re<a,b>) of dc -> bulk part of _jac_array_raw (no rows, no k0, no mask, dOm=0)."""
    K, M, n = core.K, core.M, core.n
    out = np.zeros((2*K+1, 2*M+1, n), complex)
    rq, wq = core.rq, core.wq
    kv = 1j*gf.kvec(K)[:, None, None]; m = core.mv[None, :, None]
    for s in range(0, len(rq), core.chunk):
        r, w = rq[s:s+core.chunk], wq[s:s+core.chunk]
        ur, ut, z, ML = _base(core, c, r)
        up = (lambda a: gf.resize(a, K, ML)) if ML != M else (lambda a: a)
        dn = (lambda a: gf.resize(a, K, M)) if ML != M else (lambda a: a)
        PS = lambda f, g: gf.product_sum([(1, f, up(g))], K, ML, real=True)   # adjoint of g -> PS(f, up(.)) band (K,M)
        Wq = (GJ.TWO_PI*w*r)[None, None, :]
        J, Arc, Atc = core._tests_live(r)
        G = W[:, :, J]
        gFr = Wq*np.einsum('kmj,mqj->kmq', G, Arc.conj(), optimize=True)
        gFt = Wq*np.einsum('kmj,mqj->kmq', G, Atc.conj(), optimize=True)
        ri = (1/r)[None, None, :]
        # forward: dFr = Om kv dur + nu i m dz ri - PS(z,Dut) - PS(Dz,ut);  dFt = Om kv dut - nu dz1 + PS(z,Dur) + PS(Dz,ur)
        cOk = np.conj(Om*kv)
        dur_b = cOk*gFr + dn(PS(z, gFt))
        dut_b = cOk*gFt - dn(PS(z, gFr))
        dz_b = np.conj(core.nu*1j*m*ri)*gFr - dn(PS(ut, gFr)) + dn(PS(ur, gFt))
        dz1_b = -core.nu*gFt
        # derive adjoint
        p0 = np.conj(1j*m*ri)*dur_b + (m**2*ri**2)*dz_b - (2*m**2*ri**3)*dz1_b
        p1 = -dut_b - ri*dz_b + (ri**2 + m**2*ri**2)*dz1_b
        p2 = -dz_b - ri*dz1_b
        p3 = -dz1_b
        Jl, Es = core._live(r)
        acc = sum(np.einsum('kmq,qj->kmj', pb, np.conj(Es[d]), optimize=True) for d, pb in enumerate((p0, p1, p2, p3)))
        out[:, :, Jl] += acc
    return out

# ---------------------------------------------------------------- rows (gal_bc hook) as an explicit real-linear map
_ROWS = {}
def rows_setup(core, Om, c):
    """Probe L(dc,0) = trace-row part of the BC hook on the dofs it depends on; store real matrix per sign of k."""
    K, M, n = core.K, core.M, core.n; sh = (2*K+1, 2*M+1, n); z0 = np.zeros(sh, complex)
    with GJ._OmegaCtx(core, Om):
        L = lambda a: GJ._apply_rows_lin(core, a, z0.copy())
        rg = np.random.default_rng(0)
        dR = rg.standard_normal(sh)+1j*rg.standard_normal(sh); S = GJ._apply_rows_lin(core, z0.copy(), dR.copy())
        tmask = np.abs(S-dR) > 0
        trow = np.unique(np.nonzero(tmask)[2])
        def _ru(j):
            e = np.zeros(sh, complex); e[:, :, j] = rg.standard_normal(sh[:2])+1j*rg.standard_normal(sh[:2]); return e
        dep = [j for j in range(n) if np.abs(L(_ru(j))).max() > 0]
        cols = []; outs = []
        for kset in ([[k] for k in range(-K, K+1)] if os.environ.get('JT_NOBATCH')=='1' else (list(range(1, K+1)), list(range(-K, 0)), [0])):
            for mi in range(2*M+1):
                for j in dep:
                    for ph in (1.0, 1j):
                        e = np.zeros(sh, complex)
                        for k in kset: e[K+k, mi, j] = ph
                        o = L(e)
                        cols.append((tuple(kset), mi, j, ph)); outs.append(o[:, :, trow])
    _ROWS.update(trow=trow, tmask=tmask[:, :, trow], fmask=tmask, dep=dep, cols=cols, outs=outs, K=K)
    return len(cols)

def _unit(sh, j):
    e = np.zeros(sh, complex); e[:, :, j] = 1.0; return e

def rowsT(core, W):
    """Adjoint of dc -> B dc (trace rows) given the probes: <W, B e_col> per probed column, split back per k."""
    K = core.K; trow = _ROWS['trow']; out = np.zeros_like(W)
    Wt = W[:, :, trow]*_ROWS['tmask']
    for (kset, mi, j, ph), o in zip(_ROWS['cols'], _ROWS['outs']):
        # o = sum_k B e_{k,mi,j,ph}; responses of different k in kset live at disjoint output k-blocks (+-k pairs) -> attribute per k
        for k in kset:
            blk = ([K+k, K-k] if k != 0 else [K]) if len(kset) > 1 else slice(None)
            v = float(np.real(np.vdot(Wt[blk], o[blk])))
            out[K+k, mi, j] += v*ph
    return out

def mult(core):
    Z = GJ._zone(core)
    if Z is None: raise NotImplementedError
    a = Z.unpack(np.ones(Z.L)); return GJ.pack_adjoint(a)[Z._rowmask]

def jacT(x, w, size):
    """Packed transpose: <J v, w> = <v, J^T w> (real), zone layout."""
    C, c, Om = GJ._ctx(x, size); Z = GJ._zone(C); K = C.K
    mu = mult(C)
    W = np.asarray(Z.unpack(w[:-1]/mu))                       # Pack^T
    W = GJ._zmask(C, W)
    G = np.zeros_like(W)
    if C.use_bc_rows:
        ti = C.basis.trace_idx; fm = np.zeros(W.shape, bool); nz = np.arange(2*C.M+1) != C.M
        fm[:, nz, ti[0]] = True; fm[:, :, ti[1]] = True
        G += rowsT_an(C, Om, W); W = W*(~fm)   # S^T zeroes trace rows
    GJ._EXACT_LIFT[0] = True
    try: G += bulkT(C, c, Om, W)
    finally: GJ._EXACT_LIFT[0] = False
    ref = gc.PHASE_REF.get(gc.size_str(size))
    if ref is not None: G[K+1] += w[-1]*1j*ref[K+1]
    G = GJ._zmask(C, G)
    out = np.zeros_like(w); out[:-1] = GJ.pack_adjoint(G)[Z._rowmask]
    eO = np.zeros_like(w); eO[-1] = 1.0; out[-1] = w @ GJ.jac_action(x, eO, size)
    return out

# ---------------------------------------------------------------- rows transpose, analytic (gal_bc.boundary_rows structure)
_RB = {}
def rowsT_an(core, Om, W):
    import gal_bc as gb
    b, K, M = core.basis, core.K, core.M
    key = (id(core), float(Om))
    if key not in _RB:
        cl = gb.closure_for(M, b.nodes[-1], 2.0/getattr(core, 'nu', gb.NU))
        blk = {kk: cl.dense_blocks(kk, Om) for kk in range(-K, K+1)}
        E = np.stack([b.eval(np.array([float(b.nodes[-1])]), d)[0] for d in range(4)], 0)
        E3w = b.eval(np.array([float(b.nodes[0])]), 3)[0]
        _RB.clear(); _RB[key] = (cl, blk, E, E3w)
    cl, blk, E, E3w = _RB[key]
    ti = b.trace_idx; nz = np.arange(2*M+1) != M
    G = np.zeros_like(W)
    for kk in range(-K, K+1):
        A, B = blk[kk]
        wA = np.zeros(2*M+1, complex); wA[nz] = W[K+kk, nz, ti[0]]
        wB = W[K+kk, :, ti[1]]
        for d in range(4):
            Tb = A[d].conj().T @ wA + B[d].conj().T @ wB          # (2M+1,)
            G[K+kk] += Tb[:, None]*np.conj(E[d])[None, :]
        if kk == 0:
            s = -float(np.real(np.vdot(wA, cl.R*cl.ssrc)))      # <W, -R ssrc D> = s*D
            al = -core.nu*1j*np.pi
            G[K, M+1] += s*np.conj(al)*E3w; G[K, M-1] += -s*np.conj(al)*E3w
    return G

# ---------------------------------------------------------------- transpose of the Oseen preconditioner (zone layout)
import scipy.linalg as _sla
def _sbH(P, f, h):
    import gal_pc as GP
    lu = f["lu"]; g = (h*np.conj(f["dc"])[:, None]) if h.ndim == 2 else h*np.conj(f["dc"])
    sh = g.shape; g = g.reshape(sh[0], -1)
    LH = lambda b: lu.solve(np.ascontiguousarray(b.astype(lu.L.dtype)), trans='H').astype(complex)
    if f.get("Beq") is not None:
        BH = f["Beq"].conj().T
        q = g.copy()
        for _ in range(GP.ZONE_REFINE): q = g + q - BH @ LH(q)
        w = LH(q)
    else:
        w = LH(g)
    return (w*np.conj(f["dr"])[:, None]).reshape(sh)

def _solve_kH(P, k, h):
    f = P.fac[k]; hc = np.asarray(h, complex)[P._zidx]
    S_H = lambda v: _sbH(P, f, v.reshape(-1, 1)).ravel()
    if f["wood"] is not None:
        Z, Vc, cf = f["wood"]
        hc = hc - Vc.conj().T @ _sla.lu_solve(cf, Z.conj().T @ hc, trans=2)
        g = S_H(hc)
    elif f.get("iwood") is not None:
        rr, U, Vc, cf = f["iwood"]
        a = S_H(hc)
        e = Vc.conj().T @ _sla.lu_solve(cf, U.conj().T @ a[rr], trans=2)
        g = S_H(hc - e)
    else:
        g = S_H(hc)
    out = np.zeros(len(P._zpos), complex); out[P._zidx] = g
    return out

def PT(P, hv):
    """Adjoint of P.apply (OseenPC, zone layout) in the real packed inner product."""
    C = P.C; K, M, n = C.K, C.M, C.n; zl = P.zl
    hy, hw = np.asarray(hv[:-1], float), float(hv[-1])
    t = (hw - P.z @ hy)/P.schur
    ybar = hy + P.phi*t; vlast = -t
    mu = GJ.pack_adjoint(zl.unpack(np.ones(zl.L)))[zl._rowmask]
    G = np.asarray(zl.unpack(ybar/mu))                       # pack^T
    G = gf.P_S(gf.make_real(G), -1)                           # self-adjoint projections
    G[K+1:] += np.conj(G[:K][::-1, ::-1]); G[:K] = 0          # conj-fill^T
    Rb = np.zeros_like(G)
    for k in range(K+1):
        Rb[K+k] = _solve_kH(P, k, G[K+k].ravel()).reshape(2*M+1, n)
    out = np.empty(len(hv)); out[:-1] = GJ.pack_adjoint(Rb)[zl._rowmask]; out[-1] = vlast
    return out

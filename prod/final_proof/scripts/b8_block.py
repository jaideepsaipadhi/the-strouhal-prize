"""b8_block.py -- memory-lean assembly of the Fix(S)-packed diagonal Galerkin block (k, k) about the time mean (146 Sec.2).

gal_jac.block(core, c, Om, k, k) allocates (2 bm + 1) x (2M+1) x n x n complex (5 GB at 16,10,48; 122 GB at 16,14,160)
and a COO copy of the full dense block.  This module computes the SAME entries (same quadrature, same formulas: the
volume part is gal_jac.block's loop body with the d- and chunk-loops exchanged; trace rows via gal_jac._probe_R and
gal_jac._trace_rows_c) but scatters each (m_out, m_in) n x n block straight into the packed real Fix(S) matrix:
  k = 0 : x = y in R^{M n},  c[0,m] = i y_m, c[0,-m] = -i y_m (m >= 1):  Lp[m, m'] = Re B(m, m') - Re B(m, -m')
          (rows = Im of outputs m >= 1; exactness of the restriction is checked by b8_orbit's fixS_invariance)
  k = 1 : z in C^{(M+1) n},  c[1,m] = c[1,-m] = z_m:  Ls[m, m'] = B(m, m') + B(m, -m') (m' > 0),  B(m, 0) (m' = 0), m >= 0
Truncation (optional, bm < 2M): volume blocks with |m_out - m_in| > bm are computed but NOT stored; their packed
entries' absolute row sums are accumulated in `drop_row` (so ||Delta||_inf <= max drop_row is exact up to rounding,
inflated).  Trace-row (closure) blocks are always kept in full.  Memory: O(nm nq n) + the packed output.
  selftest:  python3 b8_block.py selftest [E,p,M]      (bit-level comparison with gal_jac.block at a small size)"""
import sys, os
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, 'gal'))
import numpy as np, scipy.sparse as sp
import gal_jac as J, gal_core as gc

TWO_PI = 2*np.pi


def _volume_arrays(core, c, Om, k, base=True):
    b = core.basis; M = core.M; mv = core.mv
    r, w = core.rq, core.wq; ri = 1/r
    Ur, Ut, Z = J._modes_of(core, c, 0, r, base=base and core.base)
    Ar, At = core.test_fields(r)
    ArW = Ar.conj()*(TWO_PI*w*r)[None, :, None]; AtW = At.conj()*(TWO_PI*w*r)[None, :, None]
    P0, P1, P2, P3 = (b.eval(r, dd) for dd in range(4))
    m_ = mv[:, None, None]
    dur = 1j*m_*P0[None]*ri[None, :, None]
    dut = -np.broadcast_to(P1[None], dur.shape)
    dz = -(P2[None] + P1[None]*ri[None, :, None] - m_**2*P0[None]*ri[None, :, None]**2)
    dz1 = -(P3[None] + P2[None]*ri[None, :, None] - P1[None]*ri[None, :, None]**2
            - m_**2*P1[None]*ri[None, :, None]**2 + 2*m_**2*P0[None]*ri[None, :, None]**3)
    return dict(Ur=Ur, Ut=Ut, Z=Z, ArW=ArW, AtW=AtW, dur=dur, dut=dut, dz=dz, dz1=dz1, ri=ri)


def _vol_block(core, V, k, Om, mo, mi):
    """n x n volume block dR_k(m_out = mo - M) / dc_k(m_in = mi - M) (gal_jac.block body, q = 0)."""
    M = core.M; mv = core.mv; d = mo - mi; a = d + M
    if not (0 <= a < 2*M + 1):
        return None
    zd, Urd, Utd = V['Z'][a][:, None], V['Ur'][a][:, None], V['Ut'][a][:, None]
    gr = -(zd*V['dut'][mi] + V['dz'][mi]*Utd)
    gt = zd*V['dur'][mi] + V['dz'][mi]*Urd
    if d == 0:
        kk = 1j*k*Om
        gr = gr + kk*V['dur'][mi] + core.nu*1j*mv[mo]*V['dz'][mi]*V['ri'][:, None]
        gt = gt + kk*V['dut'][mi] - core.nu*V['dz1'][mi]
    return V['ArW'][mo].T @ gr + V['AtW'][mo].T @ gt


def packed_block(core, c, Om, k, bm=None, drag_border=True):
    """Returns (Lp, drop_row, extra).  k = 0: real (M n)^2 (drag border eliminated iff drag_border, i.e. L0^D;
    drag_border=False gives L0).  k = 1: complex ((M+1) n)^2.  extra: dict(ti, nm)."""
    M, n = core.M, core.n; nm = 2*M + 1
    bm = 2*M if bm is None else int(bm)
    V = _volume_arrays(core, c, Om, k)
    use_rows = core.use_bc_rows
    if use_rows:
        ti, TR = J._probe_R(core, Om)
        import gal_bc as bc
        orig = bc.bordered_k0
        if not drag_border:
            bc.bordered_k0 = lambda core_, eps=1.0: tuple(np.zeros_like(q) for q in orig(core_, eps))
        try:
            Tc = J._trace_rows_c(core, Om, k, k, 2*M)
        finally:
            bc.bordered_k0 = orig
    N = M*n if k == 0 else (M + 1)*n
    dt = float if k == 0 else complex
    dense = (bm >= 2*M) and N <= int(os.environ.get('B8_DENSE_MAX', '16000'))
    Lp = np.zeros((N, N), dt) if dense else []          # else: COO triples of the kept nonzeros (sparse output, memory ~ nnz)
    I, Jx = np.meshgrid(np.arange(n), np.arange(n), indexing='ij')
    drop = np.zeros(N); dcol = np.zeros(N)
    outs = range(M + 1, nm) if k == 0 else range(M, nm)
    for mo in outs:
        ro = (mo - M - (1 if k == 0 else 0))*n
        for mi in range(nm):
            m_in = mi - M
            if k == 0 and m_in == 0: continue
            B = _vol_block(core, V, k, Om, mo, mi)
            if B is None:
                B = np.zeros((n, n), complex)
            if use_rows:
                B[ti] = TR[mo] @ B
            keep = abs(mo - mi) <= bm
            Tk = None
            if use_rows and (mo, mi) in Tc:
                if keep: B[ti] += Tc[(mo, mi)]
                else: Tk = np.zeros((n, n), complex); Tk[ti] = Tc[(mo, mi)]    # closure kept, volume dropped
            if k == 0:
                col = (abs(m_in) - 1)*n; sgn = 1.0 if m_in > 0 else -1.0
                blk = sgn*B.real; tk = None if Tk is None else sgn*Tk.real
            else:
                col = abs(m_in)*n; blk = B; tk = Tk
            if not keep:
                ab = np.abs(blk); drop[ro:ro + n] += ab.sum(1); dcol[col:col + n] += ab.sum(0)
                if tk is None: continue
                blk = tk
            if dense:
                Lp[ro:ro + n, col:col + n] += blk
            else:
                nz = blk != 0
                if nz.any(): Lp.append(((ro + I[nz]).astype(np.int32), (col + Jx[nz]).astype(np.int32), blk[nz]))
    if not dense:     # csr sums duplicate (row, col) pairs (k = 0 folds m' and -m' into one column block)
        Lp = sp.csr_matrix((np.concatenate([t[2] for t in Lp]), (np.concatenate([t[0] for t in Lp]), np.concatenate([t[1] for t in Lp]))),
                           shape=(N, N))
    # float row/column sums of <= 2 nm n nonnegative terms: relative rounding <= gamma_{2 nm n} < 1e-9 here
    infl = 1 + 4*(2*nm*n)*2.0**-53
    drop = drop*infl + (drop > 0)*1e-300; dcol = dcol*infl + (dcol > 0)*1e-300
    return Lp, drop, dict(ti=ti if use_rows else None, nm=nm, dcol=dcol, bm=bm, dense=dense)


def drop_profile(core, c, Om, k):
    """Per-row dropped mass for every truncation level, WITHOUT storing the block (146 Sec.2.3):
    returns (rho, D) with rho[bm] >= max_row sum_{|m_out - m_in| > bm} |packed volume entries| (bm = 0..2M), and the
    per-|d| maxima D[d] = max_row sum_{|m_out - m_in| = d}.  Closure blocks are always kept, so they are excluded.
    (Complex k = 1: sums of |z|; the realified row sum is <= 2x this, the caller doubles.)"""
    M, n = core.M, core.n; nm = 2*M + 1
    V = _volume_arrays(core, c, Om, k)
    if core.use_bc_rows:
        ti, TR = J._probe_R(core, Om)
    N = M*n if k == 0 else (M + 1)*n
    R = np.zeros((2*M + 1, N))
    outs = range(M + 1, nm) if k == 0 else range(M, nm)
    for mo in outs:
        ro = (mo - M - (1 if k == 0 else 0))*n
        for mi in range(nm):
            if k == 0 and mi == M: continue
            B = _vol_block(core, V, k, Om, mo, mi)
            if B is None: continue
            if core.use_bc_rows: B[ti] = TR[mo] @ B
            R[abs(mo - mi), ro:ro + n] += np.abs(B.real if k == 0 else B).sum(1)
    infl = 1 + 4*(2*nm*n)*2.0**-53
    tail = np.cumsum(R[::-1], 0)[::-1]                    # tail[d] = sum_{d' >= d}
    rho = np.array([float((tail[b + 1].max() if b + 1 <= 2*M else 0.0)*infl) for b in range(2*M + 1)])
    return rho, R.max(1)


def _dn(A): return A.toarray() if sp.issparse(A) else A


def selftest(size='4,8,6'):
    import json
    E, p, M = (int(v) for v in size.split(','))
    s = f"{E},{p},{M},1"
    core = gc._core_for(s); nj = core.n; nm = 2*M + 1
    rng = np.random.default_rng(3)
    x = rng.standard_normal(gc.x_len(s))*0.05; x[-1] = 0.45
    c, Om = gc.unpack_x(x, s)
    import gal_bc as bc
    out = {}
    for db in (True, False):
        orig = bc.bordered_k0
        if not db: bc.bordered_k0 = lambda core_, eps=1.0: tuple(np.zeros_like(q) for q in orig(core_, eps))
        try: L0 = J.block(core, c, Om, 0, 0).tocsr()
        finally: bc.bordered_k0 = orig
        rows, cols, vals = [], [], []
        for m in range(1, M + 1):
            for j in range(nj):
                rows += [(M + m)*nj + j, (M - m)*nj + j]; cols += [(m - 1)*nj + j]*2; vals += [1j, -1j]
        Q0 = sp.csr_matrix((vals, (rows, cols)), shape=(nm*nj, M*nj))
        sel = np.concatenate([np.arange((M + m)*nj, (M + m + 1)*nj) for m in range(1, M + 1)])
        ref = (L0 @ Q0).tocsr()[sel].imag.toarray()
        Lp, dr, _ = packed_block(core, c, Om, 0, drag_border=db); Lp = _dn(Lp)
        out['k0_drag%d' % db] = float(np.abs(Lp - ref).max()/np.abs(ref).max())
    # drag-border elimination (b8_orbit uses L0 + border (Up, -Vp, 1) instead of assembling L0^D twice)
    LpD = _dn(packed_block(core, c, Om, 0, drag_border=True)[0]); Lp0 = _dn(packed_block(core, c, Om, 0, drag_border=False)[0])
    Uc, Vc = bc.bordered_k0(core); ti0 = int(np.asarray(core.basis.trace_idx)[0])
    u = np.zeros(nm*nj, complex); v = Vc.ravel().astype(complex)
    for mo in range(nm):
        if mo != M: u[mo*nj + ti0] = Uc[mo, ti0]
    Up = u[sel].imag[:, None]; vQ = (Q0.T @ v)[None, :]
    out['elim_packed'] = float(np.abs(LpD - Lp0 - Up @ vQ.real).max()/np.abs(LpD).max())
    out['drag_imag_rel'] = float(np.abs(vQ.imag).max()/np.abs(vQ.real).max())
    LQ0 = (L0 @ Q0).tocsr(); out['fixS_invariance_k0'] = float(abs(LQ0 - Q0 @ sp.csr_matrix(Lp0)).max()/abs(LQ0).max())
    L1 = J.block(core, c, Om, 1, 1).tocsr()
    rows, cols, vals = [], [], []
    for m in range(0, M + 1):
        for j in range(nj):
            rows.append((M + m)*nj + j); cols.append(m*nj + j); vals.append(1.0)
            if m: rows.append((M - m)*nj + j); cols.append(m*nj + j); vals.append(1.0)
    Q1 = sp.csr_matrix((np.array(vals, complex), (rows, cols)), shape=(nm*nj, (M + 1)*nj))
    ref1 = (L1 @ Q1).tocsr()[np.arange(M*nj, nm*nj)].toarray()
    Lp1 = _dn(packed_block(core, c, Om, 1)[0])
    out['k1'] = float(np.abs(Lp1 - ref1).max()/np.abs(ref1).max())
    # truncation bookkeeping: dropped part equals the removed entries
    bmT = 3
    LpT, drT, exT = packed_block(core, c, Om, 0, bm=bmT); dcT = exT['dcol']
    Lf = _dn(packed_block(core, c, Om, 0)[0])
    LpT = LpT.toarray()
    out['trunc_rowsum_ok'] = bool(np.all(np.abs(Lf - LpT).sum(1) <= drT*(1 + 1e-9) + 1e-14))
    out['trunc_colsum_ok'] = bool(np.all(np.abs(Lf - LpT).sum(0) <= dcT*(1 + 1e-9) + 1e-14))
    out['trunc_drop_max'] = float(drT.max()); out['PASS'] = bool(max(out['k0_drag1'], out['k0_drag0'], out['k1'], out['elim_packed'], out['fixS_invariance_k0']) < 1e-13 and out['trunc_rowsum_ok'] and out['trunc_colsum_ok'])
    print(json.dumps(out)); return out


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'selftest':
        r = selftest(sys.argv[2] if len(sys.argv) > 2 else '4,8,6'); sys.exit(0 if r['PASS'] else 1)
    raise SystemExit(__doc__)

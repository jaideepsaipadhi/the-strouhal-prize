#!/usr/bin/env python3
"""gal_dns.py -- IMEX time stepper for the SAME Galerkin discretisation as gal_core, used to produce the
time-periodic seed xbar = [gf.pack(c, -1).ravel(), Omega] by direct simulation (DNS) + time-Fourier fit.

Discretisation (identical to gal_core.Core, K = 0 slice, time kept continuous):
  psi(t, r, th) = psi_base + sum_m c_m(t, j) e^{im th} phi_j(r),  psi_base = (r - 2 + 1/r) sin th (gal_bc),
  rows  <F, A y_{m,j}>  (Stokes pairing, gal_core.Core.residual) with Omega d_tau -> d_t:
      Mass_m c_m' + nu Visc_m c_m + NL_m(c) = 0             (non-trace rows, and q = 2 / m = 0 flux rows)
      Mass_m = <u(phi_j e^{im th}), A y_{m,i}>,  Visc_m = <(im/r zeta, -zeta_r), A y>, both incl. the test
      pressure harmonic pi_y (rank-2 per m: pa, pb of gal_core._pi_coef);
      NL = <(-Z U_th, Z U_r) + nu(im/r Z_b, -Z_b,r), A y>, Z/U TOTAL (base + perturbation), products in theta
      pseudospectral with 3/2 padding and truncation to |m| <= M == gf.product (alias-free, exact).
  Trace rows = gal_bc.boundary_rows at k = 0: row A (q = 0, m != 0; drag D lagged: running mean),
      row B (q = 1, all m; normalised by its om_r block; m-coupled -> capacitance solve, fully implicit).
      (For k != 0 gal_bc's row B depends on k Omega; the DNS uses the k = 0 closure -- see --rowb-dt.)
IMEX: SBDF1/2/3 (implicit: mass + viscous + all boundary rows; explicit: advection incl. base cross terms).
Per m the implicit operator is sparse-banded + rank 2 (pressure rows): one block-diagonal SuperLU factor per dt
(all m >= 0 stacked) + Woodbury; m < 0 by Hermitian symmetry.  Row B couples m: (2M+1)^2 capacitance LU.

Pipeline: base + small asymmetric perturbation -> shedding -> saturation test on the lift amplitude ->
period T from upward lift zero crossings (last --nper periods) -> Ns samples over one period (Lagrange cubic in t)
-> DFT to K harmonics -> P_S / make_real -> pack (gal_seed_spec.to_packed, same meta as the seeders).

CLI:  python3 gal_dns.py --layout doc80|doc80_small|E,p --M 603 --Re 65 --dt 2e-3 --t_end 600 --K 25 \
        --out xbar_seed.npz [--threads N] [--workers P] [--checkpoint ck.npz] [--init other_ck.npz] [--verify KV,MV]
        [--rowb-dt]
Parallel (--workers P, DNSPool): P forked processes; worker w owns a contiguous radial slab of quadrature chunks
(advection: fields, theta-FFT products and projection are r-local) and a contiguous range of m (mass product,
own SuperLU per m + Woodbury).  One step = 2 pipe round trips (p1: SBDF rhs + per-m solve + traces; master: row-B
capacitance = one dense gemv; p2: row-B correction, barrier, NL chunks, barrier, NL gather into the history ring).
Prolongation: --init CK starts from any gal_dns checkpoint (other M: zero-padded/truncated in m; other radial
layout: gal_newton.radial_transfer), keeps t and D; run small, saturate, then --init at the large size.
"""
import os, re, sys, time, json, argparse, signal


def _early_threads():
    # --workers > 1 without --threads: forked workers must not each inherit a full BLAS/OMP pool (M3)
    nw = [sys.argv[i + 1] for i, a in enumerate(sys.argv[:-1]) if a == '--workers'] + \
        [a.split('=', 1)[1] for a in sys.argv if a.startswith('--workers=')]
    if nw and nw[-1].isdigit() and int(nw[-1]) > 1 and not any(a.startswith('--threads') for a in sys.argv):
        for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
            os.environ[v] = '1'
    for i, a in enumerate(sys.argv):
        if a == '--threads' and i + 1 < len(sys.argv) or a.startswith('--threads='):
            n = a.split('=', 1)[1] if '=' in a else sys.argv[i + 1]
            for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
                os.environ[v] = str(n)


_early_threads()
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.fft as sfft
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gal_fourier as gf
from gal_basis import RadialBasis, uniform_geometric

TWO_PI = 2 * np.pi
LIFT_DELTA = 1.0 / 128.0
SBDF = {1: (1.0, [1.0], [1.0]),
        2: (1.5, [2.0, -0.5], [2.0, -1.0]),
        3: (11.0 / 6, [3.0, -1.5, 1.0 / 3], [3.0, -3.0, 1.0])}


def log(*a):
    print('[dns]', *a, flush=True)


def rss_gb():
    try:
        with open('/proc/self/status') as f:
            for l in f:
                if l.startswith('VmRSS'):
                    return int(l.split()[1]) / 2**20
    except Exception:  # noqa
        pass
    return float('nan')


# ====================================================================== basis
def make_basis(layout, lift=None):
    """'doc80' | 'doc80_small' | 'E,p' (gal_core.make_basis(E, p), honours GAL_LIFT unless lift given)."""
    if layout in ('doc80', 'doc80_small'):
        return RadialBasis.from_layout(layout, delta=LIFT_DELTA if (lift is None or lift) else None)
    E, p = [int(s) for s in layout.split(',')[:2]]
    if lift is None:
        lift = os.environ.get('GAL_LIFT', '0') != '0'
    if lift:
        _R = float(os.environ.get('GAL_R', '100')); el = uniform_geometric(E, _R - LIFT_DELTA) + [(_R - LIFT_DELTA, _R)]
        return RadialBasis(el, [p] * E + [5])
    return RadialBasis(uniform_geometric(E, float(os.environ.get('GAL_R', '100'))), p)


def hermite_transfer(B1, B2, npts=None):
    """Matrix T (B2.n x B1.n): C^2 Hermite interpolation of B1 functions at B2's nodes (vertex dofs exact:
    psi, psi', psi'' incl. the r = 100 traces) + least-squares bubbles per B2 element.  Exact when B1's function
    is in B2's space element-wise; used for no-lift -> lift (the thin [100 - 1/128, 100] quintic then carries the
    exact traces; LSQ transfer (gal_newton.radial_transfer) weights that element by ~delta and misfits psi_rrr(R))."""
    nodes = np.asarray(B2.nodes, float)
    T = np.zeros((B2.n, B1.n))
    vert = sorted(B2.vertex_idx.items(), key=lambda kv: kv[1])
    for (i, q), j in vert:
        x = nodes[i]
        # evaluate at the node from the inside of B1's element containing it (C^2: q <= 2 continuous)
        T[j] = B2.hnode[i] ** q * B1.eval(np.array([x]), q)[0]
    bub = np.array(sorted(B2.bubble_idx.values()), int)
    if len(bub):
        rq, wq = B2.quad(npts or (max(B1.deg, B2.deg) + 4))
        w = np.sqrt(wq * rq)[:, None]
        E2 = B2.eval(rq, 0)
        resid = B1.eval(rq, 0) - E2[:, [j for _, j in vert]] @ T[[j for _, j in vert]]
        T[bub] = np.linalg.lstsq(w * E2[:, bub], w * resid, rcond=None)[0]
    return T


# polynomial-in-m coefficient algebra: dict power -> array over quadrature points
def _pmul(a, b):
    out = {}
    for pa, fa in a.items():
        for pb, fb in b.items():
            out[pa + pb] = out.get(pa + pb, 0) + fa * fb
    return out


def _padd(a, b):
    out = dict(a)
    for p, f in b.items():
        out[p] = out.get(p, 0) + f
    return out


def _peval(a, m, nq):
    """a(m) for an array of m -> (len(m), nq)."""
    out = np.zeros((len(m), nq), complex)
    for p, f in a.items():
        out += (m.astype(float) ** p)[:, None] * np.broadcast_to(f, (nq,))[None, :]
    return out


# ====================================================================== the stepper
class DNS:
    def __init__(self, basis, M, Re=65.0, dt=1e-3, order=3, npts=None, Omega_guess=0.44, drag_tau=20.0,
                 dtn=None, rowb_dt=False, lift_set=False, workers=0):
        import gal_core
        import gal_bc
        self.gc, self.bc = gal_core, gal_bc
        self.B, self.M, self.Re, self.nu = basis, int(M), float(Re), 2.0 / float(Re)
        self.n, self.R = basis.n, basis.nodes[-1]
        self.core = gal_core.Core(basis, 0, self.M, nu=self.nu, npts=npts)   # quadrature + pi_coef identical
        self.rq, self.wq = self.core.rq, self.core.wq
        self.nq = len(self.rq)
        self.mv = np.arange(self.M + 1)                  # m >= 0 stored; c[-m] = conj c[m]
        self.nm = self.M + 1
        self.Wq = TWO_PI * self.wq * self.rq
        self.order, self.dt = int(order), float(dt)
        self.Omega_guess = Omega_guess
        self.drag_tau = drag_tau
        self.dtn = dtn
        self.rowb_dt = rowb_dt
        self.Nth = sfft.next_fast_len(3 * self.M + 2, real=True)
        self._setup_elements()
        self._setup_coeffs()
        self._setup_matrices()
        self._setup_bc()
        self._setup_lin(lift_set)
        self.keep, self.rowsA, self.rowsB = self._bc_rows()      # dt-independent; inherited by the workers
        if workers and int(workers) > 1:          # fork BEFORE the first factorization (workers own the LUs)
            if self.nS:
                raise ValueError('DNSPool: the lift-set (--dns-lift) path is serial only')
            self.pool = DNSPool(self, workers)
        self.factor(self.dt, self.order)

    # ---------------- element blocks of the basis at quadrature points
    def _setup_elements(self):
        B, r = self.B, self.rq
        E = [B.eval(r, d) for d in range(4)]
        self.Pd = [sp.csr_matrix(e) for e in E]         # (nq, n)
        self.PdT = [p.T.tocsr() for p in self.Pd]
        e_of = B._locate(r)
        self.blocks = []
        for e in range(len(B.elems)):
            qs = np.where(e_of == e)[0]
            if not len(qs):
                continue
            js = np.where(np.any(np.stack([np.abs(E[d][qs]) for d in range(4)]).sum(0) > 0, axis=0))[0]
            P = [np.ascontiguousarray(E[d][qs][:, js]) for d in range(4)]
            Pc = np.ascontiguousarray(np.hstack([p.T for p in P]))   # (nd, 4 nq_e)
            Ps = np.ascontiguousarray(np.vstack(P))                   # (4 nq_e, nd)
            self.blocks.append((qs.min(), qs.max() + 1, js, P, Pc, Ps))
        self.Ewall = np.stack([B.eval(np.array([B.nodes[0]]), d)[0] for d in range(4)])   # (4, n)
        self.ER = np.stack([B.eval(np.array([self.R]), d)[0] for d in range(4)])
        base = self.bc.base_modes(r)[1]                   # (4, nq) coefficient of e^{i th}
        self.base_p = base
        self.base_wall = self.bc.base_modes(np.array([B.nodes[0]]))[1][:, 0]

    def fields_p(self, c):
        """c (nm, n) -> [p0..p3] (nm, nq) by element blocks (real dgemm on stacked Re/Im: numpy's mixed
        complex@real matmul does not use BLAS)."""
        nr = c.shape[0]
        cr = np.concatenate([c.real, c.imag], 0)
        out = np.empty((4, 2 * nr, self.nq))
        for q0, q1, js, P, Pc, Ps in self.blocks:
            y = cr[:, js] @ Pc                                   # (2nr, 4 nq_e)
            out[:, :, q0:q1] = y.reshape(2 * nr, 4, q1 - q0).transpose(1, 0, 2)
        return [out[d, :nr] + 1j * out[d, nr:] for d in range(4)]

    def project_v(self, v):
        """sum_d v_d (nr, nq) @ P_d -> (nr, n)."""
        nr = v[0].shape[0] if not np.isscalar(v[0]) else v[3].shape[0]
        R = np.zeros((2 * nr, self.n))
        V = np.empty((4, 2 * nr, self.nq))
        for d in range(4):
            vd = v[d] if not np.isscalar(v[d]) else np.zeros((nr, self.nq))
            V[d, :nr], V[d, nr:] = vd.real, vd.imag
        for q0, q1, js, P, Pc, Ps in self.blocks:
            loc = V[:, :, q0:q1].transpose(1, 0, 2).reshape(2 * nr, -1) @ Ps
            R[:, js] += loc
        return R[:nr] + 1j * R[nr:]

    # ---------------- test-side coefficients (Stokes pairing with A y, gal_core.Core.test_fields)
    def _setup_coeffs(self):
        r = self.rq
        ri = 1 / r
        W = self.Wq
        # R[m,j] = sum_q v_d P_d[q,j] + conj(pa) sA + conj(pb) sB ;  v_d = alpha_d Gr + beta_d Gt
        self.alpha = {0: {3: -1j * W * ri ** 3}, 1: {1: 1j * W * ri ** 2}, 2: {1: 1j * W * ri}, 3: {}}
        self.beta = {0: {2: 2 * W * ri ** 3}, 1: {0: -W * ri ** 2, 2: -W * ri ** 2}, 2: {0: W * ri}, 3: {0: W}}
        nu = self.nu
        # trial fields of phi_j e^{im th}: Gr = sum_e gamma_e P_e, Gt = sum_e delta_e P_e
        self.mass_g = {0: {1: 1j * ri}}, {1: {0: -np.ones_like(r)}}
        self.visc_g = ({2: {1: -1j * nu * ri}, 1: {1: -1j * nu * ri ** 2}, 0: {3: 1j * nu * ri ** 3}},
                       {3: {0: nu * np.ones_like(r)}, 2: {0: nu * ri}, 1: {0: -nu * ri ** 2, 2: -nu * ri ** 2},
                        0: {2: 2 * nu * ri ** 3}})
        mu = self.mv.astype(float)
        with np.errstate(under='ignore'):
            self.q1 = (r[None, :] / self.R) ** mu[:, None]
            self.q2 = r[None, :] ** (-mu[:, None])
        M = self.M
        self.pa = np.conj(self.core.pa[M:])              # conj(pa) for m >= 0   (nm, n)
        self.pb = np.conj(self.core.pb[M:])
        self.prow = np.where(np.any(np.abs(self.pa) + np.abs(self.pb) > 0, axis=0))[0]

    def proj(self, Gr, Gt):
        """Galerkin rows of the velocity-form field (Gr, Gt) (nm, nq) -> (nm, n) (gal_core pairing)."""
        m = self.mv
        v = []
        for d in range(4):
            a = _peval(self.alpha[d], m, self.nq) if self.alpha[d] else 0
            b = _peval(self.beta[d], m, self.nq)
            v.append(a * Gr + b * Gt)
        R = self.project_v(v)
        mu = m.astype(float)[:, None]
        ri = (1 / self.rq)[None, :]
        W = self.Wq[None, :]
        sA = np.sum(W * self.q1 * (Gr * mu * ri - 1j * mu * Gt * ri), axis=1)
        sB = np.sum(W * self.q2 * (-Gr * mu * ri - 1j * mu * Gt * ri), axis=1)
        R += self.pa * sA[:, None] + self.pb * sB[:, None]
        return R

    def _gram(self, gd):
        """dict power -> sparse (n, n): sum_{d,e} P_d^T diag(alpha_d gamma_e + beta_d delta_e) P_e."""
        gam, dlt = gd
        coef = {}
        for d in range(4):
            for e in range(4):
                c = {}
                if self.alpha[d] and e in gam:
                    c = _padd(c, _pmul(self.alpha[d], gam[e]))
                if e in dlt:
                    c = _padd(c, _pmul(self.beta[d], dlt[e]))
                for p, f in c.items():
                    coef.setdefault(p, []).append((d, e, np.broadcast_to(f, (self.nq,))))
        out = {}
        for p, lst in coef.items():
            rows, cols, vals = [], [], []
            for q0, q1, js, P, _, _ in self.blocks:
                loc = 0
                for d, e, f in lst:
                    loc = loc + P[d].T @ (f[q0:q1, None] * P[e])
                jj = np.repeat(js, len(js)), np.tile(js, len(js))
                rows.append(jj[0]); cols.append(jj[1]); vals.append(np.asarray(loc).ravel())
            out[p] = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                   shape=(self.n, self.n))
        return out

    def _press_rows(self, gd):
        """(sA, sB) (nm, n): pressure-harmonic row functionals of the trial fields."""
        gam, dlt = gd
        m = self.mv
        mu = m.astype(float)[:, None]
        ri = (1 / self.rq)[None, :]
        W = self.Wq[None, :]
        sA = np.zeros((self.nm, self.n), complex)
        sB = np.zeros((self.nm, self.n), complex)
        for e in range(4):
            g = _peval(gam[e], m, self.nq) if e in gam else 0
            h = _peval(dlt[e], m, self.nq) if e in dlt else 0
            fA = W * self.q1 * (g * mu * ri - 1j * mu * h * ri)
            fB = W * self.q2 * (-g * mu * ri - 1j * mu * h * ri)
            sA += (self.PdT[e] @ fA.T).T
            sB += (self.PdT[e] @ fB.T).T
        return sA, sB

    def _setup_matrices(self):
        self.GM = self._gram(self.mass_g)
        self.GV = self._gram(self.visc_g)
        self.sM = self._press_rows(self.mass_g)
        self.sV = self._press_rows(self.visc_g)
        # constant explicit forcing: base viscous term nu (im/r Zb, -Zb') at m = 1
        g = self.base_p
        r = self.rq
        zb = -(g[2] + g[1] / r - g[0] / r ** 2)
        zb1 = -(g[3] + g[2] / r - g[1] / r ** 2 - g[1] / r ** 2 + 2 * g[0] / r ** 3)
        Gr = np.zeros((self.nm, self.nq), complex); Gt = np.zeros_like(Gr)
        if self.M >= 1:
            Gr[1] = self.nu * 1j * zb / r
            Gt[1] = -self.nu * zb1
        self.F_base = self.proj(Gr, Gt)

    def op_rows(self, m, G, s):
        """sparse matrix sum_p m^p G_p (without pressure rows)."""
        A = None
        for p, Gp in G.items():
            t = Gp * (float(m) ** p)
            A = t if A is None else A + t
        return A

    # ---------------- r = R closure (k = 0), gal_bc.Closure
    def _setup_bc(self):
        M, R = self.M, self.R
        self.cl = self.bc.closure_for(M, R, self.Re, dtn=self.dtn)
        self.dtn_mode = self.bc.resolve_dtn(M, self.dtn)      # resolved 'symbol' | 'exact' (checkpoint meta)
        ti = self.B.trace_idx
        self.ti = ti
        A, Bd = self.cl.dense_blocks(0, self.Omega_guess)
        Q = -Bd[3]
        lu = sla.lu_factor(Q)
        self.Bt = [sla.lu_solve(lu, Bd[d]) for d in range(3)]    # normalised row B: sum_d Bt_d T_d - T3 = 0
        self.Bcat = np.ascontiguousarray(np.hstack(self.Bt))
        self.Bdiag = np.stack([np.diag(b) for b in self.Bt])      # (3, N)
        T0 = self.bc._base_trace(R, M)                             # (4, N) base traces
        self.rowB_const = sum(self.Bt[d] @ T0[d] for d in range(3)) - T0[3]
        self.rowA_base0 = self.cl.rows(0, self.Omega_guess, T0, 0.0)[0]           # D = 0
        self.rowA_dD = -self.R * self.cl.ssrc
        if self.rowb_dt:   # d/d(lambda_e) of the normalised row B (time-derivative term, symbol FD)
            h = 1e-4
            _, Bh = self.cl.dense_blocks(1, h)
            _, Bm = self.cl.dense_blocks(1, -h)
            Qh, Qm = -Bh[3], -Bm[3]
            dB = [(sla.solve(Qh, Bh[d]) - sla.solve(Qm, Bm[d])) / (2j * h) for d in range(3)]
            self.Bdt = dB
        else:
            self.Bdt = None

    def rowB_full(self, cfull_T, hist_T=None):
        """T (4, N) perturbation traces -> normalised row B (N,) incl. base.  With --rowb-dt (self.Bdt) the
        row is B(0) + lambda_e dB/dlambda_e, lambda_e -> d/dt discretised by the SBDF formula: the new-level part
        is in Beffcat (= Bt + g0/dt Bdt, set by factor), hist_T (list of (4, N) traces, newest first) gives the rest."""
        if self.Bdt is None or hist_T is None:
            return self.Bcat @ cfull_T[:3].ravel() - cfull_T[3] + self.rowB_const
        a = SBDF[self.order_f][1]
        Th = sum(ai * hist_T[min(i, len(hist_T) - 1)] for i, ai in enumerate(a))
        return (self.Beffcat @ cfull_T[:3].ravel() - cfull_T[3] + self.rowB_const
                - self.Bdtcat @ Th[:3].ravel() / self.dt_f)

    def traces_full(self, c):
        """(4, 2M+1) r = R traces of a state c (m >= 0 storage)."""
        return np.einsum('dn,mn->dm', self.ER, self.full(c))

    # ---------------- implicit operator
    def _bc_rows(self):
        """(keep (nm, n) bool, rowsA, rowsB (nm, n)): trace rows replaced by gal_bc rows A (m != 0), B (all m)."""
        n, nm, ti, ER = self.n, self.nm, self.ti, self.ER
        keep = np.ones((nm, n), bool)
        rowsA = np.zeros((nm, n), complex)
        rowsB = np.zeros((nm, n), complex)
        for m in range(nm):
            if m != 0:
                rowsA[m] = self.R * ER[1] + m * ER[0]
                keep[m, ti[0]] = False
            rowsB[m] = sum(self.Bdiag[d, self.M + m] * ER[d] for d in range(3)) - ER[3]
            keep[m, ti[1]] = False
        return keep, rowsA, rowsB

    def _mblock(self, m, dt, g0):
        """implicit operator of mode m: sparse A_m (csc, trace rows replaced) + rank-2 pressure (U (n,2), V (2,n))."""
        ti = self.ti
        # row replacement without lil (lil's per-entry Python objects fragment the heap: ~9 MB/m retained)
        A = (g0 * self.op_rows(m, self.GM, None) + dt * self.op_rows(m, self.GV, None)).tocsr()
        mask = np.ones(self.n)
        rr, cc, vv = [], [], []
        for q, row in ((0, self.rowsA[m]), (1, self.rowsB[m])):
            if q == 0 and m == 0:
                continue
            mask[ti[q]] = 0.0
            nzc = np.nonzero(row)[0]
            rr.append(np.full(len(nzc), ti[q])); cc.append(nzc); vv.append(row[nzc])
        A = sp.diags(mask) @ A + sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                                               shape=A.shape)
        A.eliminate_zeros()
        U = np.stack([self.pa[m] * self.keep[m], self.pb[m] * self.keep[m]], 1)
        V = np.stack([g0 * self.sM[0][m] + dt * self.sV[0][m], g0 * self.sM[1][m] + dt * self.sV[1][m]], 0)
        return A.tocsc(), U, V

    def factor(self, dt, order):
        t0 = time.time()
        g0 = SBDF[order][0]
        n, nm, ti = self.n, self.nm, self.ti
        pool = getattr(self, 'pool', None)
        if pool is not None:
            pool.factor(dt, g0)
        else:
            blocks, Us, Vs = [], [], []
            for m in range(nm):
                A, U, V = self._mblock(m, dt, g0)
                blocks.append(A); Us.append(U); Vs.append(V)
            Abig = sp.block_diag(blocks, format='csc')
            self.lu = spla.splu(Abig, permc_spec='COLAMD')
            self.U = np.stack(Us)            # (nm, n, 2)
            self.V = np.stack(Vs)            # (nm, 2, n)
            Z = self._bsolve(np.moveaxis(self.U, 2, 1).reshape(nm, 2, n).transpose(1, 0, 2))  # (2, nm, n)
            self.Z = np.moveaxis(Z, 0, 2)    # (nm, n, 2)
            cap = np.eye(2)[None] + np.einsum('mkn,mnl->mkl', self.V, self.Z)
            self.cap = np.linalg.inv(cap)
        self.g0, self.dt_f, self.order_f = g0, dt, order
        # capacitance: (i) the m-coupled row B, (ii) implicit base advection on the lift set S
        M, N = self.M, 2 * self.M + 1
        e = np.zeros((nm, n), complex); e[:, ti[1]] = 1.0
        self.w = self.solve_blocks(e)                                   # w_m = A_m^{-1} e_{ti1}
        wS = []
        for jj in sorted(set(j for _, j in self.S)):
            e = np.zeros((nm, n), complex); e[:, jj] = 1.0
            wS.append((jj, self.solve_blocks(e)))
        wSd = dict(wS)
        WS = np.zeros((self.nS, n), complex)                            # columns A^{-1} e_s (full m)
        for s_, (m_, j_) in enumerate(self.S):
            v = wSd[j_][abs(m_)]
            WS[s_] = v if m_ >= 0 else np.conj(v)
        self.WS = WS
        wf = self.full(self.w)
        TdB = np.einsum('dn,mn->dm', self.ER, wf)                      # (4, N)
        TdS = np.einsum('dn,sn->ds', self.ER, WS)                       # (4, nS)
        mS = np.array([m_ for m_, _ in self.S], int) + M
        jS = np.array([j_ for _, j_ in self.S], int)
        Beff = self.Bt if self.Bdt is None else [self.Bt[d] + (g0 / dt) * self.Bdt[d] for d in range(3)]
        if self.Bdt is not None:
            self.Beffcat = np.ascontiguousarray(np.hstack(Beff))
            self.Bdtcat = np.ascontiguousarray(np.hstack(self.Bdt))
        self.TdB = TdB
        G11 = sum(Beff[d] * TdB[d][None, :] for d in range(3)) - np.diag(TdB[3])
        G12 = sum(self.Bt[d][:, mS] * TdS[d][None, :] for d in range(3))
        G12[mS, np.arange(self.nS)] -= TdS[3]
        Xh = np.zeros((self.nS, N), complex)
        Xh[np.arange(self.nS), mS] = wf[mS, jS]
        same = mS[:, None] == mS[None, :]
        Xy = np.where(same, WS[:, jS].T, 0)                              # Xy[s', s''] = w_{s''}[j_{s'}]
        LS = dt * self.LS
        G = np.block([[G11, G12], [LS @ Xh, np.eye(self.nS) + LS @ Xy]])
        self.Glu = sla.lu_factor(G)
        self._mS, self._jS = mS, jS
        L = pool.lu_nnz() if pool is not None else self.lu.L.nnz + self.lu.U.nnz
        log('factor: dt=%g order=%d  LU nnz %.3g (%.1f MB)  capacitance %d  cond %.2e  [%.1fs]' % (
            dt, order, L, L * 16 / 2**20, G.shape[0], np.linalg.cond(G), time.time() - t0))

    def enable_parallel(self, nw, chunks_per_worker=2):
        """fork nw workers (DNSPool) for the advection term, the mass product and the per-m solves; refactor."""
        if nw is None or int(nw) <= 1:
            return self
        if self.nS:
            raise ValueError('DNSPool: the lift-set (--dns-lift) path is serial only')
        self.pool = None
        for a in ('lu', 'Z', 'U', 'V', 'cap'):
            self.__dict__.pop(a, None)
        self.pool = DNSPool(self, nw, chunks_per_worker)
        self.factor(self.dt_f, self.order_f)
        return self

    def _bsolve(self, b):
        """block solve; b (..., nm, n) complex."""
        sh = b.shape
        x = self.lu.solve(np.ascontiguousarray(b.reshape(-1, self.nm * self.n).T))
        return x.T.reshape(sh)

    def solve_blocks(self, b):
        if getattr(self, 'pool', None) is not None:
            return self.pool.solve(b)
        y = self._bsolve(b)
        t = np.einsum('mkn,mn->mk', self.V, y)
        t = np.einsum('mkl,ml->mk', self.cap, t)
        return y - np.einsum('mnk,mk->mn', self.Z, t)

    def full(self, c):
        """(nm, ...) m >= 0 -> (2M+1, ...) Hermitian."""
        return np.concatenate([np.conj(c[:0:-1]), c], 0)

    # ---------------- explicit terms
    def to_grid(self, a):
        return sfft.irfft(a, n=self.Nth, axis=0, workers=-1) * self.Nth

    def from_grid(self, f):
        return sfft.rfft(f, axis=0, workers=-1)[:self.nm] / self.Nth

    # ---------------- radially chunked advection (r-local: every chunk of quadrature points is independent)
    def make_chunks(self, nchunk):
        """split the quadrature points into ~nchunk pieces, never across an element (js = element dofs)."""
        nqe = [q1 - q0 for q0, q1, *_ in self.blocks]
        tgt = max(1, int(np.ceil(self.nq / max(1, nchunk))))
        ch = []
        for (q0, q1, js, P, Pc, Ps), ne in zip(self.blocks, nqe):
            npc = max(1, int(round(ne / tgt)))
            cuts = np.linspace(0, ne, npc + 1).round().astype(int)
            for a, b in zip(cuts[:-1], cuts[1:]):
                if b <= a:
                    continue
                Pd = [p[a:b] for p in P]
                ch.append((q0 + a, q0 + b, js, np.ascontiguousarray(np.hstack([p.T for p in Pd])),
                           np.ascontiguousarray(np.vstack(Pd))))
        return ch

    def _pev(self, a, q0, q1):
        """polynomial-in-m coefficient restricted to quadrature slice -> (nm, q1-q0) (or 0)."""
        if not a:
            return 0
        out = 0
        mf = self.mv.astype(float)[:, None]
        for p, f in a.items():
            f = np.broadcast_to(f, (self.nq,))[None, q0:q1]
            out = out + (mf ** p if p else 1.0) * f
        return out

    def nl_chunk(self, cr, ch, fftw=1):
        """advection rows of one radial chunk.  cr = [Re c; Im c] (2nm, n).  Returns (loc (nm, nd), sA, sB)."""
        q0, q1, js, Pc, Ps = ch
        nm, nqc = self.nm, q1 - q0
        y = cr[:, js] @ Pc                                         # (2nm, 4 nqc)
        y = y.reshape(2 * nm, 4, nqc)
        p = y[:nm] + 1j * y[nm:]                                  # (nm, 4, nqc)
        p0, p1, p2 = p[:, 0], p[:, 1], p[:, 2]
        if self.M >= 1:
            g = self.base_p[:, q0:q1]
            p0[1] += g[0]; p1[1] += g[1]; p2[1] += g[2]
        m = self.mv.astype(float)[:, None]
        ri = (1 / self.rq[q0:q1])[None, :]
        Ur = 1j * m * p0 * ri
        Z = -(p2 + p1 * ri - m ** 2 * p0 * ri ** 2)
        Nt_ = self.Nth
        Zg = sfft.irfft(Z, n=Nt_, axis=0, workers=fftw)
        Ug = sfft.irfft(p1, n=Nt_, axis=0, workers=fftw)           # = -Ut grid
        Nr = sfft.rfft(Zg * Ug, axis=0, workers=fftw)[:nm] * Nt_                # -Z*Ut, Ut = -p1
        Vg = sfft.irfft(Ur, n=Nt_, axis=0, workers=fftw)
        Nt = sfft.rfft(Zg * Vg, axis=0, workers=fftw)[:nm] * Nt_
        V = np.empty((2 * nm, 4, nqc))
        for d in range(4):
            a = self._pev(self.alpha[d], q0, q1)
            b = self._pev(self.beta[d], q0, q1)
            v = a * Nr + b * Nt
            V[:nm, d], V[nm:, d] = v.real, v.imag
        loc = V.reshape(2 * nm, 4 * nqc) @ Ps
        mu = m
        W = self.Wq[None, q0:q1]
        sA = np.sum(W * self.q1[:, q0:q1] * (Nr * mu * ri - 1j * mu * Nt * ri), axis=1)
        sB = np.sum(W * self.q2[:, q0:q1] * (-Nr * mu * ri - 1j * mu * Nt * ri), axis=1)
        return loc[:nm] + 1j * loc[nm:], sA, sB

    def _nl_finish(self, R, sA, sB):
        return R + self.pa * sA[:, None] + self.pb * sB[:, None] + self.F_base

    def explicit(self, c):
        """NL rows (nm, n) = advection(total) + base viscous (radially chunked; pooled if enable_parallel)."""
        if getattr(self, 'pool', None) is not None:
            return self.pool.explicit(c)
        if not hasattr(self, '_chunks1'):
            self._chunks1 = self.make_chunks(len(self.blocks))
        cr = np.concatenate([c.real, c.imag], 0)
        R = np.zeros((self.nm, self.n), complex)
        sA = np.zeros(self.nm, complex); sB = np.zeros(self.nm, complex)
        for ch in self._chunks1:
            loc, a, b = self.nl_chunk(cr, ch, fftw=1)
            R[:, ch[2]] += loc
            sA += a; sB += b
        return self._nl_finish(R, sA, sB)

    def explicit_ref(self, c):
        """reference (unchunked) implementation, kept for tests."""
        p0, p1, p2, p3 = self.fields_p(c)
        if self.M >= 1:
            g = self.base_p
            p0[1] += g[0]; p1[1] += g[1]; p2[1] += g[2]; p3[1] += g[3]
        m = self.mv.astype(float)[:, None]
        ri = (1 / self.rq)[None, :]
        Ur = 1j * m * p0 * ri
        Ut = -p1
        Z = -(p2 + p1 * ri - m ** 2 * p0 * ri ** 2)
        Zg = self.to_grid(Z)
        Nr = -self.from_grid(Zg * self.to_grid(Ut))
        Nt = self.from_grid(Zg * self.to_grid(Ur))
        return self.proj(Nr, Nt) + self.F_base

    def forces(self, c):
        f1 = c[1] @ self.Ewall[3] + self.base_wall[3] if self.M >= 1 else 0
        return TWO_PI * self.nu * np.imag(f1), TWO_PI * self.nu * np.real(f1)   # (Fx = C_d, Fy = C_l)

    # ---------------- one step
    def step(self, hist_c, hist_N, D):
        """hist_c[0] = c^n, hist_c[1] = c^{n-1}, ...; hist_N likewise (explicit rows).  Returns c^{n+1}."""
        g0, a, b = SBDF[self.order_f]
        dt = self.dt_f
        cm = sum(ai * hist_c[i] for i, ai in enumerate(a))
        rhs = self.apply_mass(cm) - dt * sum(bi * hist_N[i] for i, bi in enumerate(b))
        # constraint rhs
        rA = -(self.rowA_base0 + self.rowA_dD * D)[self.M:]
        rhs[1:, self.ti[0]] = rA[1:]
        rhs[:, self.ti[1]] = 0.0
        c0 = self.solve_blocks(rhs)
        cf = self.full(c0)
        T = np.einsum('dn,mn->dm', self.ER, cf)
        x0 = cf[self._mS, self._jS]
        hT = [self.traces_full(h_) for h_ in hist_c] if self.Bdt is not None else None
        rhsG = np.concatenate([-self.rowB_full(T, hT), -dt * (self.LS @ x0)])
        z = sla.lu_solve(self.Glu, rhsG, check_finite=False)
        M, N = self.M, 2 * self.M + 1
        h, y = z[:N], z[N:]
        c = c0 + h[M:, None] * self.w
        pos = self._mS >= M
        np.add.at(c, self._mS[pos] - M, y[pos, None] * self.WS[pos])
        return c

    # ---------------- implicit base advection restricted to the lift set S (rows = cols = S)
    def proj_m(self, Gr, Gt, mvals):
        """Galerkin rows for arbitrary signed m per row: Gr, Gt (nr, nq) -> (nr, n)."""
        m = np.asarray(mvals)
        v = []
        for d in range(4):
            a = _peval(self.alpha[d], m, self.nq) if self.alpha[d] else 0
            b = _peval(self.beta[d], m, self.nq)
            v.append(a * Gr + b * Gt)
        R = self.project_v(v)
        mu = np.abs(m).astype(float)[:, None]
        ms = m.astype(float)[:, None]
        r = self.rq[None, :]
        with np.errstate(under='ignore'):
            q1 = (r / self.R) ** mu
            q2 = r ** (-mu)
        W = self.Wq[None, :]
        sA = np.sum(W * q1 * (Gr * mu / r - 1j * ms * Gt / r), axis=1)
        sB = np.sum(W * q2 * (-Gr * mu / r - 1j * ms * Gt / r), axis=1)
        pa = np.conj(self.core.pa[self.M + m])
        pb = np.conj(self.core.pb[self.M + m])
        return R + pa * sA[:, None] + pb * sB[:, None]

    def _setup_lin(self, lift_set):
        """S = [(m, j)]: trace psi_rr dof for every m (+ the m = 0 flux dof); LS[s, s'] = rows s of the
        base-advection linearisation applied to the unit perturbation s'.  Empty S if lift_set is False."""
        M, ti = self.M, self.ti
        S = []
        if lift_set:
            for m in range(-M, M + 1):
                S.append((m, int(ti[2])))
            S.append((0, int(ti[0])))
        self.S = S
        self.nS = len(S)
        self.LS = np.zeros((self.nS, self.nS), complex)
        if not S:
            return
        r = self.rq
        bm = self.bc.base_modes(r)
        idx = {s_: i for i, s_ in enumerate(S)}
        P = [self.Pd[d].toarray() for d in range(4)]
        rows_G, rows_T, mo, cols = [], [], [], []
        for i, (m, j) in enumerate(S):
            p0, p1, p2 = P[0][:, j], P[1][:, j], P[2][:, j]
            ure, ute = 1j * m * p0 / r, -p1
            ze = -(p2 + p1 / r - m * m * p0 / r ** 2)
            for sgn in (1, -1):
                mp = m + sgn
                if abs(mp) > M:
                    continue
                g = bm[sgn]
                urb, utb = 1j * sgn * g[0] / r, -g[1]
                zb = -(g[2] + g[1] / r - g[0] / r ** 2)
                rows_G.append(-(ze * utb + zb * ute)); rows_T.append(ze * urb + zb * ure)
                mo.append(mp); cols.append(i)
        Rr = self.proj_m(np.array(rows_G), np.array(rows_T), mo)
        for k, (mp, i) in enumerate(zip(mo, cols)):
            for jj in set(j for _, j in S):
                if (mp, jj) in idx:
                    self.LS[idx[(mp, jj)], i] += Rr[k, jj]

    def LS_rows(self, c):
        """(nm, n) rows: LS applied to the S-part of c (m >= 0 storage)."""
        out = np.zeros_like(c)
        if not self.nS:
            return out
        cf = self.full(c)
        y = self.LS @ cf[self._mS, self._jS]
        pos = self._mS >= self.M
        out[self._mS[pos] - self.M, self._jS[pos]] = y[pos]
        return out

    def explicit_split(self, c):
        return self.explicit(c) - self.LS_rows(c)

    def _gapply(self, G, c):
        """(sum_p m^p G_p) c_m for all m at once."""
        mf = self.mv.astype(float)[:, None]
        out = 0
        for p, Gp in G.items():
            out = out + (mf ** p) * (Gp @ c.T).T
        return out

    def apply_mass(self, c):
        if getattr(self, 'pool', None) is not None:
            out = self.pool.mass(c)
            out[~self.keep] = 0.0
            return out
        out = self._gapply(self.GM, c)
        out += self.pa * np.einsum('mn,mn->m', self.sM[0], c)[:, None] + \
            self.pb * np.einsum('mn,mn->m', self.sM[1], c)[:, None]
        out[~self.keep] = 0.0
        return out

    # ---------------- full-rows check (for tests): Galerkin rows of c at time-derivative cdot
    def rows_of(self, c, cdot=None):
        R = self.explicit(c)
        vis = self._gapply(self.GV, c)
        vis += self.pa * np.einsum('mn,mn->m', self.sV[0], c)[:, None] + \
            self.pb * np.einsum('mn,mn->m', self.sV[1], c)[:, None]
        R = R + vis
        if cdot is not None:
            R = R + self.apply_mass_full(cdot)
        return R

    def apply_mass_full(self, c):
        return self._gapply(self.GM, c) + self.pa * np.einsum('mn,mn->m', self.sM[0], c)[:, None] + \
            self.pb * np.einsum('mn,mn->m', self.sM[1], c)[:, None]



# ====================================================================== process pool (fork + shared memory)
def _shared(shape, dtype):
    import mmap
    nb = int(np.prod(shape)) * np.dtype(dtype).itemsize
    buf = mmap.mmap(-1, max(nb, 1), flags=mmap.MAP_SHARED, prot=mmap.PROT_READ | mmap.PROT_WRITE)
    return np.frombuffer(buf, dtype=dtype, count=int(np.prod(shape))).reshape(shape)


class PoolDead(RuntimeError):
    """a DNSPool worker died / hung; the pool has been terminated."""


class DNSPool:
    """nw forked workers.  Worker w owns (i) a contiguous range of radial chunks of the advection term
    (r-local; FFT in theta per chunk), (ii) a contiguous range of Fourier modes m for the mass product and the
    per-m implicit solves (its own SuperLU factor + rank-2 Woodbury per m).  State in/out through MAP_SHARED
    buffers; commands through pipes.  Static data (matrices, quadrature, chunk projectors) inherited by fork."""

    _CMDS = ('nl', 'mass', 'factor', 'solve', 'p1', 'p2', 'stop')

    def __init__(self, d, nw, chunks_per_worker=2):
        import multiprocessing as mp
        self.d, self.nw = d, int(nw)
        nm, n = d.nm, d.n
        # chunks of <= ~96 quadrature points (cache-sized: (Nth x nq_chunk) theta grids), >= chunks_per_worker each
        ch = d.make_chunks(max(self.nw * chunks_per_worker, int(np.ceil(d.nq / 96))))
        # contiguous chunk ranges balanced by quadrature count
        cost = np.array([c[1] - c[0] for c in ch], float)
        cut = np.searchsorted(np.cumsum(cost), np.linspace(0, cost.sum(), self.nw + 1)[1:-1])
        self.cranges = np.split(np.arange(len(ch)), cut)
        self.chunks = ch
        self.spans = [np.unique(np.concatenate([ch[i][2] for i in r])) if len(r) else np.zeros(0, int)
                      for r in self.cranges]
        # m ranges balanced (cost ~ uniform in m)
        mcut = np.linspace(0, nm, self.nw + 1).round().astype(int)
        self.mranges = [np.arange(a, b) for a, b in zip(mcut[:-1], mcut[1:])]
        self.C = _shared((nm, n), complex)
        self.O = _shared((nm, n), complex)
        tot = sum(len(s) for s in self.spans)
        self.NB = _shared((nm, max(tot, 1)), complex)
        self.off = np.concatenate([[0], np.cumsum([len(s) for s in self.spans])])
        self.SAB = _shared((self.nw, 2, nm), complex)
        self.INFO = _shared((self.nw,), float)
        self.TW = _shared((self.nw, len(self._CMDS)), float)      # worker compute seconds per command
        self.twall = dict((c, 0.0) for c in self._CMDS)             # master wall seconds per command
        # fused-step state: history rings (4 state slots: SBDF3 + the 4-point sampling interpolation)
        self.nslot = 4
        self.HC = _shared((self.nslot, nm, n), complex)
        self.HN = _shared((3, nm, n), complex)
        self.TT = _shared((4, nm), complex)
        self.H = _shared((nm,), complex)
        ctx = mp.get_context('fork')
        self.bar = ctx.Barrier(self.nw)
        self.master_pid = os.getpid()
        self.bar_timeout = float(os.environ.get('GAL_DNS_BARRIER_TIMEOUT', '600'))
        self.cs, self.ns_ = [], []          # slot indices, newest first
        self._gkey = None
        self.conns, self.procs = [], []
        for w in range(self.nw):
            a, b = ctx.Pipe()
            pr = ctx.Process(target=self._loop, args=(w, b), daemon=True)
            pr.start()
            b.close()
            self.conns.append(a); self.procs.append(pr)
        import atexit
        atexit.register(self.close)

    # ---------------- worker side
    def _loop(self, w, conn):
        # shield the workers: a group-wide SIGTERM/SIGINT/SIGHUP (k8s, timeout, ^C) must reach only the master,
        # which finishes the step, checkpoints and stops the pool (exit 7); die with the master (PDEATHSIG)
        for sg in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
            signal.signal(sg, signal.SIG_IGN)
        try:
            import ctypes
            ctypes.CDLL('libc.so.6', use_errno=True).prctl(1, signal.SIGKILL, 0, 0, 0)   # PR_SET_PDEATHSIG
            if os.getppid() != self.master_pid:
                os._exit(1)
        except Exception:  # noqa
            pass
        try:
            from threadpoolctl import threadpool_limits
            threadpool_limits(1)
        except Exception:  # noqa
            pass
        try:   # fixed mmap threshold: SuperLU's large per-factor work arrays otherwise land on the brk heap
            import ctypes   # (glibc raises the threshold dynamically) and fragment it: ~10 MB/m retained
            libc = ctypes.CDLL('libc.so.6')
            libc.mallopt(-3, 1 << 17)      # M_MMAP_THRESHOLD
            libc.mallopt(-1, 1 << 20)      # M_TRIM_THRESHOLD
        except Exception:  # noqa
            pass
        d = self.d
        span = self.spans[w]
        pos = {j: i for i, j in enumerate(span)}
        cols = [np.array([pos[j] for j in self.chunks[i][2]], int) for i in self.cranges[w]]
        mych = [(ch[0], ch[1], cc, ch[3], ch[4]) for ch, cc in zip([self.chunks[i] for i in self.cranges[w]], cols)]
        ms = self.mranges[w]
        mf = ms.astype(float)[:, None]
        lus = {}
        ti = d.ti

        def nl(C):
            Cs = C[:, span]
            cr = np.concatenate([Cs.real, Cs.imag], 0)           # only this worker's radial dofs
            buf = np.zeros((d.nm, len(span)), complex)
            sA = np.zeros(d.nm, complex); sB = np.zeros(d.nm, complex)
            for ch in mych:
                loc, a, b = d.nl_chunk(cr, ch, fftw=1)
                buf[:, ch[2]] += loc
                sA += a; sB += b
            self.NB[:, self.off[w]:self.off[w + 1]] = buf
            self.SAB[w, 0], self.SAB[w, 1] = sA, sB

        def gather(out):                                          # rows ms of the reduced NL rows
            R = np.zeros((len(ms), d.n), complex)
            for v in range(self.nw):
                if len(self.spans[v]):
                    R[:, self.spans[v]] += self.NB[ms, self.off[v]:self.off[v + 1]]
            sA, sB = self.SAB[:, 0, ms].sum(0), self.SAB[:, 1, ms].sum(0)
            out[ms] = R + d.pa[ms] * sA[:, None] + d.pb[ms] * sB[:, None] + d.F_base[ms]

        def mass(c):
            out = 0
            for p, Gp in d.GM.items():
                out = out + (mf ** p) * (Gp @ c.T).T
            return out + d.pa[ms] * np.einsum('mn,mn->m', d.sM[0][ms], c)[:, None] + \
                d.pb[ms] * np.einsum('mn,mn->m', d.sM[1][ms], c)[:, None]

        def solve(m, b):
            lu, V, Z, cap, _ = lus[int(m)]
            y = lu.solve(np.ascontiguousarray(b))
            return y - Z @ (cap @ (V @ y))

        while True:
            cmd, arg = conn.recv()
            tw0 = time.process_time()
            try:
                if cmd == 'stop':
                    break
                if cmd == 'nl':
                    nl(self.C)
                elif cmd == 'mass':
                    if len(ms):
                        self.O[ms] = mass(self.C[ms])
                elif cmd == 'factor':
                    dt, g0 = arg
                    lus.clear()
                    nnz = 0
                    for m in ms:
                        A, U, V = d._mblock(int(m), dt, g0)
                        lu = spla.splu(A, permc_spec='COLAMD')
                        Z = lu.solve(np.ascontiguousarray(U.astype(complex)))
                        cap = np.linalg.inv(np.eye(2) + V @ Z)
                        lus[int(m)] = (lu, V, Z, cap, None)
                        e = np.zeros(d.n, complex); e[ti[1]] = 1.0
                        lus[int(m)] = (lu, V, Z, cap, solve(m, e))       # w_m = A_m^{-1} e_{ti1}
                        nnz += lu.L.nnz + lu.U.nnz
                        if os.environ.get('GAL_DNS_MEMDEBUG') and m % 25 == 0:
                            priv = sum(int(l.split()[1]) for l in open('/proc/self/smaps_rollup')
                                       if l.startswith('Private')) / 2**20
                            print('[dns-worker %d] m=%d rss %.2f GB private %.2f GB  LU nnz(m) %d A nnz %d' % (
                                w, m, rss_gb(), priv, lu.L.nnz + lu.U.nnz, A.nnz), file=sys.stderr, flush=True)
                    self.INFO[w] = nnz
                elif cmd == 'solve':
                    for m in ms:
                        self.O[m] = solve(m, self.C[m])
                elif cmd == 'p1':      # SBDF rhs + per-m solve into slot `new`; traces of c0
                    sc, a_, sn, b_, dt, rA, new = arg
                    if len(ms):
                        cm = sum(ai * self.HC[s][ms] for s, ai in zip(sc, a_))
                        rhs = mass(cm) - dt * sum(bi * self.HN[s][ms] for s, bi in zip(sn, b_))
                        rhs[~d.keep[ms]] = 0.0
                        nzm = ms >= 1
                        rhs[nzm, ti[0]] = rA[ms[nzm]]
                        rhs[:, ti[1]] = 0.0
                        for i, m in enumerate(ms):
                            y = solve(m, rhs[i])
                            self.HC[new][m] = y
                        self.TT[:, ms] = d.ER @ self.HC[new][ms].T
                elif cmd == 'p2':      # row-B correction, then NL rows of the new state into HN[newN]
                    new, newN = arg
                    for m in ms:
                        self.HC[new][m] += self.H[m] * lus[int(m)][4]
                    self.bar.wait(self.bar_timeout)
                    nl(self.HC[new])
                    self.bar.wait(self.bar_timeout)
                    if len(ms):
                        gather(self.HN[newN])
                self.TW[w, self._CMDS.index(cmd)] += time.process_time() - tw0
                conn.send(('ok', None))
            except Exception as e:  # noqa
                import traceback
                import threading       # break peers out of the barrier, but never block on a lock a dead peer holds
                threading.Thread(target=self._try_abort_barrier, daemon=True).start()
                conn.send(('err', traceback.format_exc()))

    def _try_abort_barrier(self):
        try:
            self.bar.abort()
        except Exception:  # noqa
            pass

    # ---------------- master side
    def _run(self, cmd, arg=None):
        t0 = time.perf_counter()
        self._run_(cmd, arg)
        self.twall[cmd] += time.perf_counter() - t0

    def timing(self):
        """{cmd: (master wall s, sum of worker compute s, max worker compute s)} since start / reset."""
        return {c: (self.twall[c], float(self.TW[:, i].sum()), float(self.TW[:, i].max()))
                for i, c in enumerate(self._CMDS) if c != 'stop'}

    def reset_timing(self):
        self.TW[...] = 0
        self.twall = dict((c, 0.0) for c in self._CMDS)

    def _run_(self, cmd, arg=None):
        """send cmd to every worker and collect replies while watching the worker sentinels: a worker that dies
        (OOM kill, SIGKILL) -> barrier aborted, pool terminated, PoolDead raised (the Runner checkpoints the last
        complete step and exits 9).  No reply within GAL_DNS_CMD_TIMEOUT s (default 2 h: 'factor' at M = 603 is
        minutes) with all workers alive -> PoolDead as well (hang)."""
        from multiprocessing.connection import wait as mpwait
        if not self.procs:
            raise PoolDead('DNSPool already closed')
        try:
            for c in self.conns:
                c.send((cmd, arg))
        except (BrokenPipeError, OSError) as e:
            self.abort(); raise PoolDead('DNSPool: send failed (%s)' % e)
        tmax = float(os.environ.get('GAL_DNS_CMD_TIMEOUT', '7200'))
        t0 = time.time()
        pending = dict((c, i) for i, c in enumerate(self.conns))
        errs = []
        while pending:
            ready = mpwait(list(pending) + [p.sentinel for p in self.procs], timeout=30.0)
            for r in ready:
                if r in pending:
                    try:
                        rep = r.recv()
                    except (EOFError, OSError):
                        self.abort(); raise PoolDead('DNSPool worker %d: pipe closed (died)' % pending[r])
                    del pending[r]
                    if rep[0] != 'ok':
                        errs.append(rep)
            dead = [i for i, p in enumerate(self.procs) if not p.is_alive()]
            if dead:
                code = self.procs[dead[0]].exitcode
                self.abort()
                raise PoolDead('DNSPool worker(s) %s died (exitcode %s) during %r' % (dead, code, cmd))
            if pending and time.time() - t0 > tmax:
                self.abort()
                raise PoolDead('DNSPool: no reply to %r from workers %s within %.0f s' % (cmd, sorted(pending.values()), tmax))
        if errs:
            if any('BrokenBarrierError' in e[1] for e in errs):
                self.abort()
                raise PoolDead('DNSPool barrier broken (timeout %.0f s or a failed peer):\n%s' % (self.bar_timeout, errs[0][1]))
            raise RuntimeError('DNSPool worker failed:\n' + errs[0][1])

    def abort(self):
        """hard stop: SIGKILL + reap all workers.  NOT bar.abort(): a worker SIGKILLed inside Barrier.wait can die
        holding the barrier's shared lock, and abort() would then block the master forever.  (Workers ignore
        SIGTERM, so SIGKILL directly; their state is disposable -- the master holds the checkpointable history.)"""
        for p in self.procs:
            try:
                if p.is_alive():
                    p.kill()
            except Exception:  # noqa
                pass
        for p in self.procs:
            p.join(timeout=10)
        self.procs = []

    # fused step (master work O(M^2) on traces only; everything O(M n) in the workers)
    def set_history(self, hc, hN):
        """load newest-first state / NL-row histories into the rings."""
        self.cs, self.ns_ = [], []
        for i, c in enumerate(hc[:self.nslot]):
            self.HC[i] = c; self.cs.append(i)
        for i, N in enumerate(hN[:3]):
            self.HN[i] = N; self.ns_.append(i)
        self.Tring = [self.d.traces_full(c) for c in hc[:3]]

    def history(self, order):
        return [self.HC[s] for s in self.cs[:order]], [self.HN[s] for s in self.ns_[:order]]

    def _gprep(self):
        """row-B capacitance as ONE dense gemv on the master (threaded BLAS): z = -Ginv rowB(T) with
        Ginv [Beff, -I] and Ginv rowB_const precomputed (G cond <~ 30, explicit inverse is harmless)."""
        d = self.d
        N = 2 * d.M + 1
        Ginv = sla.lu_solve(d.Glu, np.eye(N, dtype=complex))
        Bc = d.Beffcat if d.Bdt is not None else d.Bcat
        self.GB = np.ascontiguousarray(np.hstack([Ginv @ Bc, -Ginv]))          # acts on T (4, N).ravel()
        self.gconst = Ginv @ d.rowB_const
        self.GBh = np.ascontiguousarray(Ginv @ d.Bdtcat) / d.dt_f if d.Bdt is not None else None
        self._gkey = (d.dt_f, d.order_f, id(d.Glu))

    def advance(self, D):
        """one SBDF step of d from the ring histories (short histories padded by repetition)."""
        d = self.d
        g0, a, b = SBDF[d.order_f]
        o = d.order_f
        sc = [self.cs[min(i, len(self.cs) - 1)] for i in range(o)]
        sn = [self.ns_[min(i, len(self.ns_) - 1)] for i in range(o)]
        new = next(i for i in range(self.nslot) if i not in self.cs[:self.nslot - 1])
        newN = next(i for i in range(3) if i not in self.ns_[:2])
        rA = -(d.rowA_base0 + d.rowA_dD * D)[d.M:]
        self._run('p1', (sc, a, sn, b, d.dt_f, rA, new))
        M = d.M
        Tf = np.concatenate([np.conj(self.TT[:, :0:-1]), self.TT], 1)          # (4, 2M+1)
        if self._gkey != (d.dt_f, d.order_f, id(d.Glu)):
            self._gprep()
        z = -(self.GB @ Tf.ravel()) - self.gconst
        if d.Bdt is not None:
            Th = sum(ai * self.Tring[min(i, len(self.Tring) - 1)] for i, ai in enumerate(a))
            z += self.GBh @ Th[:3].ravel()
        self.H[...] = z[M:]
        if d.Bdt is not None:
            self.Tring = [Tf + d.TdB * z[None, :]] + self.Tring[:2]
        self._run('p2', (new, newN))
        self.cs = [new] + self.cs[:self.nslot - 1]
        self.ns_ = [newN] + self.ns_[:2]
        return self.HC[new]

    def explicit(self, c):
        d = self.d
        self.C[...] = c
        self._run('nl')
        R = np.zeros((d.nm, d.n), complex)
        for w in range(self.nw):
            if len(self.spans[w]):
                R[:, self.spans[w]] += self.NB[:, self.off[w]:self.off[w + 1]]
        sA, sB = self.SAB[:, 0].sum(0), self.SAB[:, 1].sum(0)
        return d._nl_finish(R, sA, sB)

    def mass(self, c):
        self.C[...] = c
        self._run('mass')
        return self.O.copy()

    def factor(self, dt, g0):
        self._run('factor', (dt, g0))

    def lu_nnz(self):
        return float(self.INFO.sum())

    def solve(self, b):
        self.C[...] = b
        self._run('solve')
        return self.O.copy()

    def close(self):
        if os.getpid() != getattr(self, 'master_pid', os.getpid()):
            return                                   # atexit inherited by a forked child: not ours
        for c, p in zip(self.conns, self.procs):
            try:
                if p.is_alive():
                    c.send(('stop', None))
            except Exception:  # noqa
                pass
        for p in self.procs:
            p.join(timeout=2)
            if p.is_alive():
                p.terminate(); p.join(timeout=5)
            if p.is_alive():
                p.kill(); p.join(timeout=5)
        self.procs = []


# ====================================================================== driver
EXIT_NOT_SATURATED = 2   # rerun with larger --t_end (resumes)
EXIT_INPUT = 6           # bad CLI / resume physics mismatch (same code as gal_newton)
EXIT_SIGNAL = 7          # SIGTERM/SIGINT/SIGHUP: checkpoint written, resumable (same code as gal_newton)
EXIT_POOL = 9            # a DNSPool worker died or hung: checkpoint of the last complete step written, resumable


def _shutdown(d):
    pool = getattr(d, 'pool', None)
    if pool is not None:
        try:
            pool.close()
        except Exception:  # noqa
            pass


class Runner:
    def __init__(self, dns, a):
        self.d, self.a = dns, a
        self.t = 0.0
        self.it = 0
        self.hc, self.hN = [], []
        self.D = None
        self.lift = []          # (t, Fx, Fy)
        self.phase = 'transient'
        self.T = None
        self.t_s = None
        self.samples = None
        self.times_c = []       # (t, c) of the last 4 states for interpolation

    # --- checkpoint
    def save(self, path):
        if not path:
            return
        tmp = '%s.%d.tmp.npz' % (path, os.getpid())
        meta = dict(it=self.it, t=self.t, D=self.D, phase=self.phase, T=self.T, t_s=self.t_s,
                    dt=self.d.dt_f, order=self.d.order_f, M=self.d.M, n=self.d.n, Re=self.d.Re,
                    layout=self.a.layout, lift=bool(self.d.B.lift_elem is not None),
                    rowb_dt=bool(self.d.Bdt is not None), dtn=self.d.dtn_mode,
                    elems=[list(map(float, e)) for e in self.d.B.elems],
                    p_list=[int(q) for q in np.atleast_1d(self.d.B.p)])
        arrs = dict(hc=np.array(self.hc), hN=np.array(self.hN), lift=np.array(self.lift),
                    tc_t=np.array([t for t, _ in self.times_c]), tc_c=np.array([c for _, c in self.times_c]))
        if self.samples is not None:
            arrs['samples'] = self.samples
        np.savez(tmp, meta=json.dumps(meta), **arrs)
        with open(tmp, 'rb+') as f:
            os.fsync(f.fileno())
        os.replace(tmp, path)

    def check_resume(self, meta, path):
        """refuse (exit 6) to continue a checkpoint written with different physics or size: Re, --rowb-dt,
        row-B DtN mode, M, radial layout.  (dt / order may change: SBDF is re-primed.)  Use --init to change
        size (prolongation) -- never --resume."""
        d = self.d
        bad = []
        if 'Re' in meta and abs(float(meta['Re']) - float(d.Re)) > 1e-12 * max(1.0, abs(d.Re)):
            bad.append('Re %g (checkpoint) != %g (--Re)' % (meta['Re'], d.Re))
        if 'rowb_dt' in meta and bool(meta['rowb_dt']) != bool(d.Bdt is not None):
            bad.append('--rowb-dt %s (checkpoint) != %s' % (bool(meta['rowb_dt']), bool(d.Bdt is not None)))
        elif 'rowb_dt' not in meta and d.Bdt is not None:
            bad.append('checkpoint predates the rowb_dt record; cannot confirm --rowb-dt')
        if meta.get('dtn') is not None and meta['dtn'] != d.dtn_mode:
            bad.append('row-B DtN %s (checkpoint) != %s' % (meta['dtn'], d.dtn_mode))
        if meta['M'] != d.M:
            bad.append('M %d (checkpoint) != %d (--M)' % (meta['M'], d.M))
        if meta['n'] != d.n or len(meta['elems']) != len(d.B.elems) or not np.allclose(
                np.array(meta['elems']), np.array(d.B.elems)):
            bad.append('radial layout n=%d/%d elems (checkpoint) != n=%d/%d elems' % (
                meta['n'], len(meta['elems']), d.n, len(d.B.elems)))
        if bad:
            log('REFUSING to resume %s: %s.  Use --init %s to start from it at a new size, or a fresh --resume '
                'path.' % (path, '; '.join(bad), path))
            _shutdown(d)
            sys.exit(EXIT_INPUT)

    def load(self, path):
        z = np.load(path, allow_pickle=False)
        meta = json.loads(str(z['meta']))
        self.check_resume(meta, path)
        self.it, self.t, self.D = meta['it'], meta['t'], meta['D']
        self.phase, self.T, self.t_s = meta['phase'], meta['T'], meta['t_s']
        self.hc, self.hN = list(z['hc']), list(z['hN'])
        self.lift = [tuple(x) for x in z['lift']]
        self.times_c = list(zip(z['tc_t'], z['tc_c']))
        if 'samples' in z:
            self.samples = z['samples']
            if len(self.samples) != self.a.Ns + 1:
                log('checkpoint samples (%d) != Ns+1 (%d): period measurement restarted' % (len(self.samples), self.a.Ns + 1))
                self._restart_measure()
        if abs(meta['dt'] - self.d.dt_f) > 1e-15 or meta['order'] != self.d.order_f:
            log('resume with a different dt/order: SBDF re-primed, lift history and period measurement restarted')
            self.hc, self.hN = self.hc[:1], [self.d.explicit_split(self.hc[0])]
            self.times_c = self.times_c[-1:]
            self._restart_measure()
        # v66: a COMPLETED sampling (the run that wrote this checkpoint already fitted) with a larger --t_end is an
        # EXTENSION: continue integrating from the saved state and re-measure the period AFTER the resume point
        # (saturation test again, honouring --t_min), keeping the lift history so the test can fire quickly.
        if self.phase == 'sampling' and self.samples is not None and self.t < self.a.t_end:
            nd = int(np.sum(np.abs(self.samples).reshape(len(self.samples), -1).sum(1) > 0))
            if nd >= len(self.samples):
                self.phase, self.samples, self.T, self.t_s = 'transient', None, None, None
                if hasattr(self, 'ns_done'):
                    del self.ns_done
                log('extension: checkpoint already sampled at t=%.3f; integrating on to t_end=%g, re-measuring '
                    'the period after t=max(t_min=%g, resume t)' % (self.t, self.a.t_end, self.a.t_min))
        log(f'resumed {path}: it={self.it} t={self.t:.3f} phase={self.phase}')

    def init_from(self, path):
        """state of another checkpoint (different M / radial layout): resize in m, radial transfer."""
        z = np.load(path, allow_pickle=False)
        meta = json.loads(str(z['meta']))
        c = z['hc'][0]
        B1 = RadialBasis([tuple(e) for e in meta['elems']], meta['p_list'],
                         lift_delta=LIFT_DELTA if meta.get('lift') else None) if meta.get('lift') else \
            RadialBasis([tuple(e) for e in meta['elems']], meta['p_list'])
        if meta.get('lift'):   # lift split: rebuild from the pre-split partition
            el = [tuple(e) for e in meta['elems']]
            el = el[:-2] + [(el[-2][0], el[-1][1])]
            B1 = RadialBasis(el, meta['p_list'][:-1], lift_delta=LIFT_DELTA)
        import gal_newton
        Tm = gal_newton.radial_transfer(B1, self.d.B)
        c2 = np.zeros((self.d.nm, self.d.n), complex)
        mm = min(c.shape[0], self.d.nm)
        c2[:mm] = c[:mm] @ Tm.T
        self.hc = [c2]
        self.hN = [self.d.explicit_split(c2)]
        self.t, self.D = float(meta['t']), meta['D']
        self.it = 0
        self.times_c = [(self.t, c2)]
        self._restart_measure()
        log(f'initialised from {path} (M {c.shape[0]-1} -> {self.d.M}, n {c.shape[1]} -> {self.d.n}, t={self.t:.2f})')

    def _restart_measure(self):
        self.lift, self.phase, self.samples, self.T, self.t_s = [], 'transient', None, None, None
        if hasattr(self, 'ns_done'):
            del self.ns_done

    def fresh(self, amp):
        d = self.d
        c = np.zeros((d.nm, d.n), complex)
        # asymmetric (cos th, even in y) perturbation: the psi-value vertex shape at the node nearest r = 3
        nodes = np.asarray(d.B.nodes)
        i = int(np.argmin(np.abs(nodes - 3.0)))
        if d.M >= 1:
            c[1, d.B.vertex_idx[(i, 0)]] = 0.5 * amp
        self.hc = [c]
        self.hN = [d.explicit_split(c)]
        self.times_c = [(0.0, c)]

    # --- lift analysis
    def crossings(self):
        L = np.array(self.lift)
        if len(L) < 10:
            return np.array([])
        t, fy = L[:, 0], L[:, 2]
        k = np.where((fy[:-1] < 0) & (fy[1:] >= 0))[0]
        # linear interpolation (dt small; error O(dt^2))
        return t[k] - fy[k] * (t[k + 1] - t[k]) / (fy[k + 1] - fy[k])

    def amp_history(self):
        L = np.array(self.lift)
        tc = self.crossings()
        out = []
        for i in range(len(tc) - 1):
            s = (L[:, 0] >= tc[i]) & (L[:, 0] < tc[i + 1])
            out.append(0.5 * (L[s, 2].max() - L[s, 2].min()))
        return tc, np.array(out)

    def status(self, t0, it0):
        d = self.d
        c = self.hc[0]
        Fx, Fy = d.forces(c)
        tc, amp = self.amp_history()
        T = np.diff(tc[-4:]).mean() if len(tc) >= 3 else float('nan')
        el = time.time() - t0
        log('it %d t=%.3f |c|=%.4e Cd=%.5f Cl=%+.5f Dbar=%.5f amp=%.4e T=%.5f St=%.6f phase=%s  %.3fs/step rss=%.2fG' % (
            self.it, self.t, np.linalg.norm(c), Fx, Fy, self.D, amp[-1] if len(amp) else 0.0, T,
            2 / T if T == T else float('nan'), self.phase, el / max(1, self.it - it0), rss_gb()))

    def saturated(self):
        tc, amp = self.amp_history()
        a = self.a
        if len(amp) < a.nper + 1:
            return False
        last = amp[-(a.nper + 1):]
        if last[-1] < 1e-3:
            return False
        amp_ok = np.max(np.abs(np.diff(last))) < a.sat_tol * last[-1]
        # v28: also require a stable period (the DNS only SEEDS Newton; a looser amplitude tol is enough when
        # the period is converged -- avoids waiting on the slow mean-drag drift after prolongation)
        tT = getattr(a, 'sat_T_tol', 0.0)
        if tT and tT > 0:
            tcr = self.crossings()
            if len(tcr) < a.nper + 2:
                return False
            P = np.diff(tcr[-(a.nper + 2):])
            T_ok = np.max(np.abs(np.diff(P))) < tT * P.mean()
            return amp_ok and T_ok
        return amp_ok

    def run(self):
        d, a = self.d, self.a
        t0, it0 = time.time(), self.it
        self.t_resume = self.t      # v66: a re-measured period starts after the resume point
        stop = {'flag': None}
        for sg in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):   # workers ignore these (DNSPool._loop)
            signal.signal(sg, lambda num, _f: stop.__setitem__('flag', signal.Signals(num).name))
        if self.D is None:
            self.D = d.forces(self.hc[0])[0]
        Ns = a.Ns
        pool = getattr(d, 'pool', None)
        if pool is not None:
            tc = self.times_c
            use_tc = len(tc) >= len(self.hc) and all(np.array_equal(tc[-1 - i][1], self.hc[i]) for i in range(len(self.hc)))
            pool.set_history([c for _, c in tc[::-1]] if use_tc else self.hc, self.hN)
            self.hc, self.hN = pool.history(d.order_f)
            if use_tc:
                self.times_c = [(t_, pool.HC[pool.cs[i]]) for i, (t_, _) in enumerate(tc[::-1][:pool.nslot])][::-1]
            else:
                self.times_c = [(self.t, pool.HC[pool.cs[0]])]
        self.lift_keep = max(1000, int(round(a.lift_window / d.dt_f)))
        while True:
            if stop['flag']:
                self.save(a.checkpoint)
                log('%s: checkpoint %s written at it=%d t=%.4f; exit %d (rerun resumes)' % (
                    stop['flag'], a.checkpoint, self.it, self.t, EXIT_SIGNAL))
                _shutdown(d)
                sys.exit(EXIT_SIGNAL)
            if self.t >= a.t_end and self.phase != 'sampling':
                log('t_end reached in phase %s' % self.phase)
                break
            order = min(d.order, len(self.hc))
            # (histories shorter than order: pad by repetition -> startup transient, harmless)
            hc = self.hc + [self.hc[-1]] * (d.order_f - len(self.hc))
            hN = self.hN + [self.hN[-1]] * (d.order_f - len(self.hN))
            if pool is not None:
                try:
                    cn = pool.advance(self.D)
                except PoolDead as e:
                    # history slots cs[:order] and NL slots ns_[:2] are untouched by an unfinished step
                    # (p1 writes the free slot, p2 gathers into ns_[2]); keep only those
                    self.hc = [np.array(c) for c in self.hc]
                    self.hN = [np.array(N) for N in self.hN[:2]]
                    self.times_c = [(t_, np.array(c)) for t_, c in self.times_c[-(pool.nslot - 1):]]
                    self.save(a.checkpoint)
                    log('ABORT: %s\n[dns] checkpoint %s written at it=%d t=%.4f (last complete step); exit %d' % (
                        e, a.checkpoint, self.it, self.t, EXIT_POOL))
                    _shutdown(d)
                    sys.exit(EXIT_POOL)
                bad = not np.all(np.isfinite(pool.TT)) or (self.it % 50 == 0 and not np.all(np.isfinite(cn)))
            else:
                cn = d.step(hc, hN, self.D)
                bad = not np.all(np.isfinite(cn))
            if bad:
                self.save(a.checkpoint + '.blowup.npz' if a.checkpoint else None)
                _shutdown(d)
                raise SystemExit('[dns] NON-FINITE state at it %d t=%.3f: reduce --dt' % (self.it, self.t))
            self.t += d.dt_f
            self.it += 1
            if pool is not None:
                self.hc, self.hN = pool.history(d.order_f)       # views on the shared rings
            else:
                Nn = d.explicit_split(cn)
                self.hc = ([cn] + self.hc)[:d.order_f]
                self.hN = ([Nn] + self.hN)[:d.order_f]
            Fx, Fy = d.forces(cn)
            self.lift.append((self.t, Fx, Fy))
            if len(self.lift) > 2 * self.lift_keep:     # bounded history (saturation test is O(len))
                self.lift = self.lift[-self.lift_keep:]
            al = min(1.0, d.dt_f / d.drag_tau)
            self.D = (1 - al) * self.D + al * Fx
            self.times_c = (self.times_c + [(self.t, cn)])[-4:]
            if self.phase == 'transient' and self.t > max(a.t_min, self.t_resume) and self.it % 50 == 0 and self.saturated():
                self.phase = 'measure'
                log('saturated at t=%.2f' % self.t)
            if self.phase == 'measure':
                tc = self.crossings()
                T = np.diff(tc[-(a.nper + 1):]).mean()
                self.T = T
                self.t_s = tc[-1] + T * a.sample_offset if self.t_s is None else self.t_s
                self.t_s = max(self.t_s, self.t)
                self.phase = 'sampling'
                self.samples = np.zeros((Ns + 1, d.nm, d.n), complex)   # + endpoint t_s + T (drift)
                self.ns_done = 0
                log('period T=%.8f (St=%.8f, Omega=%.8f) from %d crossings; sampling %d pts on [%.3f, %.3f)' % (
                    T, 2 / T, TWO_PI / T, a.nper + 1, Ns, self.t_s, self.t_s + T))
            if self.phase == 'sampling':
                self._sample()
                if self.ns_done >= Ns + 1:
                    self.save(a.checkpoint)
                    break
            if self.it % a.status == 0:
                self.status(t0, it0)
            if a.checkpoint and self.it % a.ck_every == 0:
                self.save(a.checkpoint)
        self.save(a.checkpoint)
        return self

    def _sample(self):
        ts = [t for t, _ in self.times_c]
        if not hasattr(self, 'ns_done'):
            self.ns_done = int(np.sum(np.abs(self.samples).reshape(len(self.samples), -1).sum(1) > 0))
        Ns = len(self.samples) - 1
        while self.ns_done <= Ns:
            tl = self.t_s + self.ns_done * self.T / Ns
            if tl > ts[-1] or len(ts) < 4 and tl > ts[-1]:
                return
            # Lagrange interpolation on the last (<=4) states
            w = np.ones(len(ts))
            for i in range(len(ts)):
                for j in range(len(ts)):
                    if i != j:
                        w[i] *= (tl - ts[j]) / (ts[i] - ts[j])
            self.samples[self.ns_done] = sum(w[i] * c for i, (_, c) in enumerate(self.times_c))
            self.ns_done += 1


def fit_harmonics(samples, K):
    """samples (Ns, nm, n) at tau_l = 2 pi l/Ns, m >= 0 -> c (2K+1, 2M+1, n) (time DFT, Hermitian in (k, m))."""
    Ns, nm, n = samples.shape
    M = nm - 1
    F = np.fft.fft(samples, axis=0) / Ns        # F[k] = (1/Ns) sum_l x_l e^{-2 pi i k l/Ns}
    c = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
    for k in range(-K, K + 1):
        ck = F[k % Ns]                          # (nm, n), m >= 0
        c[K + k, M:] = ck
    # m < 0: c[k, -m] = conj c[-k, m]
    c[:, :M] = np.conj(c[::-1, :M:-1])
    return c


def closure_project(B, c, Omega, Re, ks=None, log=log):
    """exact per-k r = R closure on the fitted orbit c (2K+1, 2M+1, n): for every harmonic k re-solve the trace
    dofs psi(R) (m != 0) and psi_r(R) (all m) so that gal_bc row A (D = drag(c)) and row B at lambda_e = ik Omega
    hold exactly (the DNS itself uses the k = 0 row B for all k).  Dense (4M+1)^2 solve per k.  Returns a copy."""
    import gal_bc
    K, M = (c.shape[0] - 1) // 2, (c.shape[1] - 1) // 2
    R = B.nodes[-1]
    cl = gal_bc.closure_for(M, R, Re)
    ti = B.trace_idx
    E = np.stack([B.eval(np.array([float(R)]), d)[0] for d in range(4)], 0)     # (4, n)
    T = np.einsum('kmj,dj->kdm', c, E)                                           # (2K+1, 4, 2M+1)
    D = float(np.real(gal_bc.drag_functional(B, c, 2.0 / Re)[0][K]))
    T0 = gal_bc._base_trace(R, M)
    N = 2 * M + 1
    nz = np.arange(N) != M
    out = c.copy()
    for k in (range(-K, K + 1) if ks is None else ks):
        Tk = T[K + k] + (T0 if k == 0 else 0)
        Ar, Br = cl.rows(k, Omega, Tk, D)
        F = np.concatenate([Ar[nz], Br])
        Ad, Bd = cl.dense_blocks(k, Omega)
        JA0 = sum(Ad[d] * E[d, ti[0]] for d in range(4)); JA1 = sum(Ad[d] * E[d, ti[1]] for d in range(4))
        JB0 = sum(Bd[d] * E[d, ti[0]] for d in range(4)); JB1 = sum(Bd[d] * E[d, ti[1]] for d in range(4))
        J = np.block([[JA0[nz][:, nz], JA1[nz]], [JB0[:, nz], JB1]])
        dl = np.linalg.solve(J, -F)
        out[K + k, nz, ti[0]] += dl[:N - 1]
        out[K + k, :, ti[1]] += dl[N - 1:]
        if abs(k) <= 1:
            T1 = np.einsum('mj,dj->dm', out[K + k], E) + (T0 if k == 0 else 0)
            A2, B2 = cl.rows(k, Omega, T1, D)
            log('closure_project k=%+d: |rows A,B| %.2e -> %.2e   |d trace| %.2e' % (
                k, np.linalg.norm(F), np.linalg.norm(np.concatenate([A2[nz], B2])), np.linalg.norm(dl)))
    return out


def test_norms(core):
    """||A y_{m,j}|| (Stokes-pairing norm of every test function), array (2M+1, n).  The thin lift element makes
    the trace test functions huge (||A y|| ~ delta^-3/2 ... : 1e7-1e8 at delta = 1/128 vs O(1) without lift), so raw
    residual rows on a lift basis are NOT comparable with a no-lift basis; R_j / ||A y_j|| is."""
    G = np.zeros((2 * core.M + 1, core.n))
    for s in range(0, len(core.rq), core.chunk):
        r, w = core.rq[s:s + core.chunk], core.wq[s:s + core.chunk]
        Ar, At = core.test_fields(r)
        G += np.einsum('mqj,q->mj', abs(Ar) ** 2 + abs(At) ** 2, TWO_PI * w * r)
    return np.sqrt(G)


def verify_core(B, c, Omega, Re, K, M, KV=None, MV=None, log=log):
    """gal_core residual of c on basis B: raw |R| (total / interior / trace / lift-element rows / by |k|) and the
    test-norm-scaled |R_j / ||A y_j|||, which is the basis-independent measure (see test_norms)."""
    import gal_core
    KV = K if KV is None else min(KV, K)
    MV = M if MV is None else min(MV, M)
    cv = gf.resize(c, KV, MV)
    core = gal_core.Core(B, KV, MV, nu=2.0 / Re)
    R = core.residual(cv, Omega)
    R0 = core.residual(np.zeros_like(cv), Omega)
    ti = B.trace_idx
    inter = np.setdiff1d(np.arange(B.n), ti)
    Gn = test_norms(core)
    Rs, R0s = R / Gn[None], R0 / Gn[None]
    out = {'total': np.linalg.norm(R), 'R(c=0)': np.linalg.norm(R0),
           'interior': np.linalg.norm(R[:, :, inter]), 'trace': np.linalg.norm(R[:, :, ti]),
           'scaled': np.linalg.norm(Rs), 'scaled R(c=0)': np.linalg.norm(R0s),
           'scaled interior': np.linalg.norm(Rs[:, :, inter]), 'scaled trace': np.linalg.norm(Rs[:, :, ti])}
    lift = B.lift_elem is not None
    if lift:
        lj = np.array([j for j in range(B.n) if B.elem_of(j) == B.lift_elem or j in set(ti)], int)
        nl_ = np.setdiff1d(np.arange(B.n), lj)
        out.update({'lift rows': np.linalg.norm(R[:, :, lj]), 'non-lift rows': np.linalg.norm(R[:, :, nl_])})
    bands = [(0, 0), (1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, KV)]
    for lo, hi in bands:
        if lo > KV:
            continue
        s = [KV + k for k in range(-min(hi, KV), min(hi, KV) + 1) if abs(k) >= lo]
        out['k%d-%d' % (lo, hi)] = np.linalg.norm(R[s])
        out['k%d-%d int' % (lo, hi)] = np.linalg.norm(R[s][:, :, inter])
    log('verify (K=%d, M=%d, n=%d, lift=%s): |R| total %.3e (interior %.3e, trace %.3e) vs |R(c=0)| %.3e' % (
        KV, MV, B.n, lift, out['total'], out['interior'], out['trace'], out['R(c=0)']))
    log('  scaled |R_j/||Ay_j||| total %.3e (interior %.3e, trace %.3e) vs c=0 %.3e   [basis-independent]' % (
        out['scaled'], out['scaled interior'], out['scaled trace'], out['scaled R(c=0)']))
    if lift:
        log('  lift element rows (incl. traces) %.3e   other rows %.3e   (raw lift rows carry ||Ay|| up to %.1e: '
            'lift conditioning, not a defect of x)' % (out['lift rows'], out['non-lift rows'], Gn[:, lj].max()))
    log('  by |k|: ' + '  '.join('%s %.2e(int %.2e)' % (k, out[k], out[k + ' int']) for k in out
                                    if k.startswith('k') and not k.endswith('int')))
    return out, R


ZONE_REFUSAL = "zone: DNS single-zone only; prolong with gal_newton"

def _has_ztok(spec):
    for t in str(spec or "").replace(" ", "").split(","):
        if re.fullmatch(r"Z(?!0$).+", t):
            return True
    return False

def zone_refusal(*specs):
    """ZONE_SPEC sec.7: gal_dns is single-zone only.  GAL_ZONE set (not '', '0') or a Z token (not Z0) in any
    size spec -> the refusal message (main exits 6); else None."""
    z = os.environ.get("GAL_ZONE", "").strip()
    if (z not in ("", "0")) or any(_has_ztok(sp) for sp in specs):
        return ZONE_REFUSAL
    return None

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--layout', '--size', dest='layout', required=True, help="doc80 | doc80_small | 'E,p' (gal_core.make_basis)")
    ap.add_argument('--lift', dest='lift', action='store_true', default=None,
                    help='OUTPUT basis with the thin lift element (size spec ...,L1).  Default: GAL_LIFT env (0), i.e. '
                         'output on the DNS basis itself (L0)')
    ap.add_argument('--no-lift', dest='lift', action='store_false')
    ap.add_argument('--M', type=int, required=True)
    ap.add_argument('--Re', type=float, default=65.0)
    ap.add_argument('--dt', type=float, required=True)
    ap.add_argument('--order', type=int, default=3, choices=(1, 2, 3))
    ap.add_argument('--t_end', '--tend', dest='t_end', type=float, required=True, help='hard stop for the transient (time units)')
    ap.add_argument('--t_min', type=float, default=0.0, help='no saturation test before this time')
    ap.add_argument('--K', type=int, default=25)
    ap.add_argument('--Ns', type=int, default=None, help='samples per period (default max(4K+4, 64))')
    ap.add_argument('--nper', type=int, default=4, help='periods used for saturation test / period estimate')
    ap.add_argument('--sat_tol', type=float, default=2e-3, help='relative lift-amplitude change per period')
    ap.add_argument('--sat_T_tol', type=float, default=0.0, help='v28: also require relative period change < this (0 = off)')
    ap.add_argument('--lift_window', type=float, default=300.0, help='time units of lift history kept (>= nper+2 periods)')
    ap.add_argument('--sample_offset', type=float, default=0.0)
    ap.add_argument('--amp', '--perturb', dest='amp', type=float, default=1e-2, help='initial asymmetric perturbation')
    ap.add_argument('--npts', type=int, default=None, help='quadrature pts/elem (default gal_core: 2p+6)')
    ap.add_argument('--dns-lift', action='store_true',
                    help='run the DNS on the lift basis itself (spuriously unstable; diagnostics only)')
    ap.add_argument('--dtn', default=None, choices=(None, 'symbol', 'exact'))
    ap.add_argument('--rowb-dt', dest='rowb_dt', action='store_true',
                    help='row B to first order in lambda_e = d/dt (k-dependent closure, Taylor at 0) instead of k = 0')
    ap.add_argument('--out', default='xbar_seed.npz')
    ap.add_argument('--checkpoint', '--resume', dest='checkpoint', default=None,
                    help='checkpoint file: resumed if it exists, written every --ck_every steps')
    ap.add_argument('--prolong', default=None, help='also write OUT.prolong.npz prolonged to this gal_core size (gal_newton.prolong_gal)')
    ap.add_argument('--ck_every', type=int, default=2000)
    ap.add_argument('--init', default=None, help='start from another gal_dns checkpoint (any M / layout)')
    ap.add_argument('--status', type=int, default=200)
    ap.add_argument('--threads', type=int, default=None)
    ap.add_argument('--workers', type=int, default=0,
                    help='forked worker processes (DNSPool: radial chunks of the advection term + per-m solves)')
    ap.add_argument('--verify', default=None, help="'full' or KV,MV: gal_core residual of the output")
    a = ap.parse_args(argv)
    zr = zone_refusal(a.layout, a.prolong)
    if zr:
        log(zr); return 6
    a.Ns = a.Ns or max(4 * a.K + 4, 64)
    # the DNS runs at --Re; everything downstream (gal_seed_spec meta, gal_core in --verify/--prolong) must agree
    if os.environ.get('GAL_RE') not in (None, repr(a.Re), '%g' % a.Re) and \
            abs(float(os.environ['GAL_RE']) - a.Re) > 1e-12 * a.Re:
        log('NOTE: env GAL_RE=%s overridden by --Re %r' % (os.environ['GAL_RE'], a.Re))
    os.environ['GAL_RE'] = repr(a.Re)
    if 'gal_core' in sys.modules and abs(sys.modules['gal_core'].RE - a.Re) > 1e-12 * a.Re:
        import gal_core as _gc
        _gc.RE, _gc.NU = a.Re, 2.0 / a.Re
    if a.lift is None:
        a.lift = os.environ.get('GAL_LIFT', '0') != '0'
    t0 = time.time()
    try:
        return _main(a, t0)
    except PoolDead as e:
        log('ABORT (pool): %s; exit %d' % (e, EXIT_POOL))
        return EXIT_POOL


# ====================================================================== memory pre-check (run_gal)
def dns_memory_gb(size, workers, K=25, lift=None, margin=1.3):
    """Modelled peak memory (GB, whole process tree) of a gal_dns run, WITHOUT building the DNS.
    size = 'LAYOUT,M' ('16,14,160', 'doc80,603', 'doc80_small,10'); workers as --workers (0/1 = serial).
    Model = per-m LU + shared state + workers (+ master static data), times `margin`:
      per m   : SuperLU factor, nnz ~ n (pmax + 6) (measured LU/n: 10.7 @8,6  14.8 @16,10  18.8 @16,14
                65.6 @doc80), ~32 B/nnz incl. index/SuperLU overhead; Woodbury Z (n x 2), w, U, V: 8 n complex
      shared  : MAP_SHARED state C, O, HC[4], HN[3] (9 nm n complex) + NB (nm x ~2n) + small rings
      master  : sM/sV/pa/pb (8 nm n complex), Ns+1 samples + checkpoint history (Ns+8) nm n complex,
                dense row-B capacitance + Bt/Bdt/Beff (8 N^2 complex, N = 2M+1)
      worker  : 0.06 GB private (interpreter + COW-touched pages; measured PSS ~0.03) + theta grids of its chunks
                (~12 arrays Nth x 96 complex); serial run = 1 worker.
    Calibration (PSS of the process tree, sandbox): 16,14,160 w4 0.24 GB (model 0.54); doc80,100 w2 0.61 GB
    (model 1.27) -- the model is conservative by ~2x.  Not included: --verify (gal_core residual, runs after the pool is shut down) and --prolong."""
    parts = str(size).split(',')
    layout, M = ','.join(parts[:-1]), int(parts[-1])
    if not layout.startswith('doc80') and len(parts) != 3:
        raise ValueError("size must be 'E,p,M' or 'doc80[_small],M': %r" % (size,))
    B = make_basis(layout, lift)
    n, nm, N = B.n, M + 1, 2 * M + 1
    pmax = max(B.p)
    Ns = max(4 * int(K) + 4, 64)
    Nth = sfft.next_fast_len(3 * M + 2, real=True)
    c16 = 16.0
    lu = nm * (n * (pmax + 6) * 32.0 + 8 * n * c16)
    shared = nm * n * c16 * 9 + nm * 2 * n * c16 + 8 * nm * c16
    master = nm * n * c16 * (8 + Ns + 1 + Ns + 8) + 8 * N * N * c16
    nw = max(int(workers or 0), 1)
    per_worker = 0.06 * 2**30 + 12 * Nth * 96 * c16
    return margin * (lu + shared + master + nw * per_worker) / 2**30


def out_size_spec(layout, M, K, lift):
    """canonical gal_core size spec of the OUTPUT x (API.md SIZE SPEC)."""
    import gal_core as gc
    if layout in ('doc80', 'doc80_small'):
        return gc.size_str('%s,%d,%d,L%d' % (layout, M, K, int(bool(lift))))
    E, p = [int(v) for v in layout.split(',')[:2]]
    return gc.size_str('%d,%d,%d,%d,L%d' % (E, p, M, K, int(bool(lift))))


def package(c, Omega, layout, M, K, lift, **extra):
    """fitted orbit c (on the OUTPUT basis make_basis(layout, lift)) -> (x, meta, size_spec) in the gal_core
    layout, labelled with the canonical size spec (API.md SIZE SPEC).  Checks len(x) == gal_core.x_len(spec)."""
    import gal_core as gc
    import gal_seed_spec as gss
    Bout = make_basis(layout, lift)
    size = out_size_spec(layout, M, K, lift)        # canonical; never '28,64,...' for doc80
    if gc.make_basis(size).n != Bout.n:
        raise AssertionError('size spec %s does not rebuild the output basis (n %d vs %d)'
                             % (size, gc.make_basis(size).n, Bout.n))
    x, meta = gss.to_packed(c, Omega, Bout, K, M, layout, gc.size_meta(size), **extra)
    meta.update(size=gc.size_meta(size), size_spec=size, lift=bool(lift),
                Re=float(extra.get('Re', float(os.environ.get('GAL_RE', '65')))))
    if x.size != gc.x_len(size):          # the contract gal_core.unpack_x / gal_newton --seed rely on
        raise AssertionError('len(x) %d != gal_core.x_len(%s) = %d' % (x.size, size, gc.x_len(size)))
    return x, meta, size


def _main(a, t0):
    Bout = make_basis(a.layout, a.lift)
    out_lift = Bout.lift_elem is not None
    # the lift element (delta = 1/128) makes the semi-discrete DAE spuriously unstable (generalised eigenvalues
    # +59, +2.6e10 at doc80_small M = 6; none without lift): the DNS runs on the SAME nodes without the lift split
    # and the fitted orbit is transferred (H^2-weighted LSQ, gal_newton.radial_transfer) to the output basis.
    B = make_basis(a.layout, False) if (out_lift and not a.dns_lift) else Bout
    log(f'layout {a.layout}: DNS n={B.n} ({len(B.elems)} elems, p {min(np.atleast_1d(B.p))}..{B.deg}) -> output '
        f'n={Bout.n} (lift={out_lift}), M={a.M}, Re={a.Re}, dt={a.dt}, SBDF{a.order}')
    d = DNS(B, a.M, a.Re, a.dt, a.order, npts=a.npts, dtn=a.dtn, lift_set=a.dns_lift, rowb_dt=a.rowb_dt,
            workers=a.workers)
    log('setup %.1fs  nq=%d Nth=%d  rss %.2f GB' % (time.time() - t0, d.nq, d.Nth, rss_gb()))
    run = Runner(d, a)
    if a.checkpoint and os.path.isfile(a.checkpoint):
        run.load(a.checkpoint)
    elif a.init:
        run.init_from(a.init)
    else:
        run.fresh(a.amp)
    run.run()
    if run.samples is None or getattr(run, 'ns_done', 0) < len(run.samples):
        log('no complete period sampled (not saturated by t_end); rerun with larger --t_end (resumes from checkpoint)')
        _shutdown(d)
        return EXIT_NOT_SATURATED
    _shutdown(d)       # workers not needed any more (verify / prolong are serial): free their memory
    Omega = TWO_PI / run.T
    smp = run.samples
    Ns = len(smp) - 1
    drift = smp[Ns] - smp[0]
    log('return defect |x(t_s+T) - x(t_s)| / |x(t_s)| = %.3e  (removed by linear detrend before the DFT)' % (
        np.linalg.norm(drift) / np.linalg.norm(smp[0])))
    smp = smp[:Ns] - (np.arange(Ns) / Ns)[:, None, None] * drift[None]
    c = fit_harmonics(smp, a.K)
    import gal_seed_spec as gss
    cS, sdef, rdef = gss.sym_real(c.copy(), inplace=False)
    Ek = [np.linalg.norm(c[a.K + k]) for k in range(a.K + 1)]
    log('fit: T=%.8f Omega=%.10f St=%.8f  Fix(S) defect %.2e  real defect %.2e  |c_k| k=0..: %s' % (
        run.T, Omega, Omega / np.pi, sdef, rdef, ' '.join('%.1e' % e for e in Ek[:8])))
    if a.verify:
        KV = MV = None
        if a.verify != 'full':
            KV, MV = [int(s) for s in a.verify.split(',')]
        if Bout is not B:
            log('residual on the DNS basis (no lift):')
            verify_core(B, cS, Omega, a.Re, a.K, a.M, KV, MV)
    if Bout is not B:
        Tm = hermite_transfer(B, Bout)
        cS = gss.sym_real(cS @ Tm.T, inplace=False)[0]
    x, meta, size = package(cS, Omega, a.layout, a.M, a.K, out_lift, source='gal_dns', dt=a.dt, order=a.order,
                            Re_seed=a.Re, Re=float(a.Re), D=float(run.D), S_defect=sdef, T=run.T,
                            dns_lift=bool(B.lift_elem is not None), rowb_dt=bool(a.rowb_dt), dtn=d.dtn_mode,
                            # REFEREE 2026-09-29: record the exact-DtN Omega anchor the residual/verify uses (None for symbol)
                            dtn_anchor=(float(__import__('gal_bc').dtn_anchor(Omega)) if d.dtn_mode == 'exact' else None))
    gss.save_packed(a.out, x, meta)
    log(f'saved {a.out}: len {x.size}  [{time.time() - t0:.1f}s, rss {rss_gb():.2f} GB]')
    if a.verify:
        log('residual of the OUTPUT x (basis n=%d, lift=%s):' % (Bout.n, out_lift))
        verify_core(Bout, cS, Omega, a.Re, a.K, a.M, KV, MV)
    if a.prolong:
        import gal_newton
        x2 = gal_newton.prolong_gal(x, size, a.prolong)
        meta2 = dict(meta, prolong_size=a.prolong, prolonged_from=size)
        p2 = a.out[:-4] + '.prolong.npz' if a.out.endswith('.npz') else a.out + '.prolong.npz'
        gss.save_packed(p2, x2, meta2)
        log(f'prolonged {size} -> {a.prolong}: saved {p2} (len {x2.size})')
    return 0


if __name__ == '__main__':
    sys.exit(main())

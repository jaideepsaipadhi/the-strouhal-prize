"""gal_checks.py -- go/no-go checks on a converged Galerkin orbit x-bar (see API.md "gal_checks").

  (a) hist    residual history monotone + final |R| threshold (stored hist AND a fresh re-evaluation)
  (b) probe   resolution probe (Galerkin resprobe, 02 v12-v13): prolong x to (p+dp, M+dM, K+dK), evaluate
              the residual there, report it by harmonic k, m-band (retained / added) and radial region
              (wall / near / far elements x retained / added radial dofs).  Flags:
                * ADDED-mode residual not small: |R_f[added]| > probe_fac * max(|R_c|, res_tol)
                * implied correction (block PC applied to R_f, when a PC is available) on the added modes
                  larger than probe_tol * |c|  -- i.e. the fine space wants coefficients the coarse
                  solution does not have
                * retained-mode residual CHANGES under refinement (|R_f[retained] - R_c| > probe_fac*max(|R_c|,
                  res_tol)): the coarse residual evaluation is not exact (quadrature / aliasing, cf. v13)
  (c) decay   coefficient decay in |k|, |m| and bubble (Legendre/Jacobi) degree per element: fitted geometric
              rate rho on the trailing half and tail estimate a_last*rho/(1-rho), relative to the profile max
  (d) wall    |omega_k| at r=1, k=1..4 (max over theta of the one-sided complex harmonic, the ff_wall_harm.py
              convention; omega = -Lap psi_TOTAL) vs FreeFEM run D reference (02 v11-v18)
  (e) stdrag  St = Omega/pi and C_d vs windows. DEFAULTS are a branch sanity window (252): St 0.135-0.150, C_d 1.30-1.50, tol 0; a failure means wrong branch, not wrong digits.
  (g) bands   INFO: fresh residual by |k| band + trace/phase rows;  (h) mem  INFO: peak RSS, cgroup
  (f) fixS    Fix(S) (26_FIXS): state defect |x - Sx|/|x| and residual equivariance |(I-P_S) R_full(x)|
              (the Fix(S)-reduced pack silently DROPS the anti-symmetric residual part; this measures it)

Every check prints PASS / FAIL / SKIP; a one-block summary ends the run; exit 1 iff any FAIL.

Backends:  --backend core (default): gal_core/gal_bc, x = gal_core.pack_x layout, --size E,p,M,K
           --backend mms : gal_mms manufactured problem (stand-in / selftest), --size p,M,K
Usage:
  python3 gal_checks.py XBAR.npz --size 24,14,120,8 [--dp 2 --dM 16 --dK 2] [--res-tol 1e-10] ...
  python3 gal_checks.py --selftest            # MMS backend end-to-end (~1 min), expected all PASS
Checkpoint: npz with x and meta (json: size, hist) as written by gal_newton; --size overrides meta.
"""
import argparse, json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_fourier as gf

FF_WALL = [0.330, 1.2e-2, 5.9e-4, 2e-5]        # 02 v11-v18, FreeFEM run D, k = 1..4
FF_ST = (0.135, 0.150)      # branch sanity window (252), not FreeFEM digits
FF_DRAG = (1.30, 1.50)


# =============================================================== radial dof identity / prolongation
def dof_keys(basis):
    """key per full-basis dof j: ('v', node, q) or ('b', elem, n)."""
    keys = [None] * basis.n
    for (i, q), j in basis.vertex_idx.items():
        keys[j] = ('v', i, q)
    inv = {}                                                 # v91 PU enrichment slots: kind-tagged keys
    for nm, d_ in (('xb', getattr(basis, 'enrich_idx', {})), ('xv', getattr(basis, 'enrich_vidx', {})),
                   ('xr', getattr(basis, 'enrich_ridx', {}))):
        if getattr(basis, '_enr_v90', False):
            for key, j in d_.items():
                inv[j] = (nm,) + tuple(key)
    for e, pcs in enumerate(basis._pieces):
        for j, cf in pcs:
            if j in inv:
                keys[j] = inv[j]
            elif isinstance(cf, tuple) and cf[0] == 'W':      # v89 enriched dof: key carries kappa (not its list slot)
                keys[j] = ('w', e, cf[1], complex(basis.enrich[1][cf[2]]), cf[3])
            elif isinstance(cf, tuple):
                keys[j] = ('b', e, cf[1])
    return keys


def zone_dof_keys(basis, zone):
    """ZONE_SPEC §8 (P10): dict (m, j) -> key for every ACTIVE (m, j); outer-only modes (M_in < |m| <= M_out)
    get dof_keys(basis)[j] prefixed with 'zo' (('zo',) + key), all others the plain key.  zone None -> None
    (single zone: use dof_keys, m-independent)."""
    if zone is None:
        return None
    keys = dof_keys(basis)
    out = {}
    for m in range(-zone.M_out, zone.M_out + 1):
        for j in zone.idx(m):
            out[(m, int(j))] = (('zo',) + tuple(keys[j])) if abs(m) > zone.M_in else keys[j]
    return out


def zone_check(c, zone):
    """inactive coefficients exactly 0 (raises otherwise); returns n_active."""
    if zone is None:
        return int(np.asarray(c).size)
    inact = ~np.asarray(zone.act)
    nz = int(np.count_nonzero(np.asarray(c)[:, inact]))
    if nz:
        raise ValueError("zone: %d inactive coefficients nonzero" % nz)
    return int(zone.act.sum()) * np.asarray(c).shape[0]


def radial_map(b1, idx1, b2, idx2):
    """(src positions, dst positions) of dofs common to both bases (same mesh required)."""
    assert np.allclose(b1.nodes, b2.nodes), "prolongation needs identical element partitions"
    k1 = [dof_keys(b1)[j] for j in idx1]
    k2 = {dof_keys(b2)[j]: t for t, j in enumerate(idx2)}
    src, dst = zip(*[(s, k2[k]) for s, k in enumerate(k1) if k in k2])
    return np.array(src), np.array(dst)


def prolong_c(c, b1, idx1, b2, idx2, K2, M2):
    c = gf.resize(c, K2, M2)
    out = np.zeros(c.shape[:2] + (len(idx2),), complex)
    s, d = radial_map(b1, idx1, b2, idx2)
    out[..., d] = c[..., s]
    return out


# =============================================================== backends
class CoreBackend:
    """gal_core (Stokes pairing) + gal_bc.  size = 'E,p,M,K'."""
    name = "core"

    def __init__(self, size):
        import gal_core
        self.gc = gal_core
        try:
            import gal_bc
            self.bc = gal_bc
        except Exception:
            self.bc = None
        self.size = size
        self.C = gal_core._core_for(size)
        self.basis, self.K, self.M = self.C.basis, self.C.K, self.C.M
        self.idx = np.arange(self.basis.n)
        self.nx = gf.fixS_dim(self.K, self.M, -1) * self.C.n + 1

    def validate(self, x):
        """Layout guard: x must be gal_core.pack_x(c, Omega) = [gf.pack(c,-1).ravel(), Omega] at self.size."""
        x = np.asarray(x)
        if x.ndim != 1:
            raise SystemExit(f"[gal_checks] x has shape {x.shape}; expected a flat vector (gal_core.pack_x layout)")
        if np.iscomplexobj(x):
            if np.abs(x.imag).max() > 1e-12 * max(np.abs(x).max(), 1e-300):
                raise SystemExit("[gal_checks] x is complex with nonzero imaginary part: not the gal_core "
                                 "Fix(S)-packed real layout (old modal/MMS checkpoint?)")
            x = x.real
        if len(x) != self.nx:
            raise SystemExit(f"[gal_checks] len(x) = {len(x)} but size {self.size} (lift={int(self.gc.LIFT)}) "
                             f"expects fixS_dim(K={self.K},M={self.M}) * n_radial({self.C.n}) + 1 = {self.nx}. "
                             "Wrong --size, GAL_LIFT mismatch, or a pre-integration (modal) gal_newton layout.")
        Om = float(x[-1])
        if not (np.isfinite(x).all() and 0.05 < Om < 5.0):
            raise SystemExit(f"[gal_checks] implausible state: Omega = {Om} (expect ~0.44), finite={np.isfinite(x).all()}")
        return np.asarray(x, float)

    def with_size(self, size):
        return CoreBackend(size)

    def refine(self, dp, dM, dK):
        d = self.gc.parse_size(self.size)            # API.md SIZE SPEC
        L = "L1" if d["lift"] else "L0"
        if d["layout"] != "uniform":                  # fixed per-element p (doc80*): refine M, K only
            return f"{d['layout']},{d['M']+dM},{d['K']+dK},{L}"
        return self.gc.size_str(f"{d['elems']},{d['p']+dp},{d['M']+dM},{d['K']+dK},{L}")

    def unpack(self, x):
        return self.gc.unpack_x(np.real(x), self.size)

    def pack(self, c, Om):
        return self.gc.pack_x(c, Om, self.size)          # v93 integration: zone-packed on a Z size (identical off)

    def residual_vec(self, x):
        return self.gc.residual(x, self.size)

    def residual_full(self, c, Om):
        """full (non-reduced) residual array incl. BC rows; anti-symmetric part retained."""
        self.C.Omega_current = Om
        return self.C.residual(c, Om)

    def residual_arr(self, x):
        c, Om = self.unpack(x)
        return self.residual_full(c, Om)

    def implied_correction(self, x, R):
        try:
            import gal_pc
            P = gal_pc.make_pc(x, self.size)
            v = gf.pack(R, -1).ravel()
            d = np.asarray(P.apply(np.concatenate([v, [0.0]])))
            return gf.unpack(d[:-1].reshape(-1, self.C.n), self.K, self.M, -1)
        except Exception as e:
            print(f"    (no preconditioner for implied correction: {type(e).__name__}: {e})")
            return None

    def wall_omega(self, c):
        """omega = -Lap psi_total at r=1 per (k, m): with psi = psi_r = 0 there, omega = -psi_rr(1)."""
        b = self.basis
        p2 = np.einsum("kmj,j->km", c, b.eval(np.array([b.nodes[0]]), 2)[0])
        if self.bc is not None:
            p2 = p2.copy()
            p2[self.K] += self.bc._base_trace(b.nodes[0], self.M)[2]
        return -p2

    def strouhal(self, Om):
        return self.bc.strouhal(Om) if self.bc is not None else Om / np.pi

    def drag(self, x):
        d = self.gc.drag(x, self.size)
        return None if d is None or not np.isfinite(d) else d


class MMSBackend:
    """gal_mms manufactured problem (forcing P_S-symmetrised so the solution lies in Fix(S)).
    size = 'p,M,K'.  x = [c.ravel() (complex), Omega]."""
    name = "mms"
    _fun = {}

    def __init__(self, size):
        import gal_mms
        self.G = gal_mms
        p, M, K = [int(s) for s in size.split(",")]
        self.size = size
        if 'psi' not in self._fun:
            MMSBackend._fun['psi'], MMSBackend._fun['f'] = gal_mms.manufactured()
        self.P = gal_mms.MMSProblem(gal_mms.default_elems(), p, K, M)
        gal_mms.set_forcing(self.P, self._fun['f'])
        self.P.f = gf.P_S(self.P.f)                    # symmetric forcing -> Fix(S) solution
        self.basis, self.K, self.M, self.idx = self.P.B, K, M, self.P.idx

    def with_size(self, size):
        return MMSBackend(size)

    def validate(self, x):
        return x

    def refine(self, dp, dM, dK):
        p, M, K = [int(s) for s in self.size.split(",")]
        return f"{p+dp},{M+dM},{K+dK}"

    def unpack(self, x):
        return x[:-1].reshape(2 * self.K + 1, 2 * self.M + 1, -1), float(np.real(x[-1]))

    def pack(self, c, Om):
        return np.concatenate([c.ravel(), [Om]])

    def residual_full(self, c, Om):
        return self.P.residual(c)

    def residual_arr(self, x):
        return self.residual_full(*self.unpack(x))

    def residual_vec(self, x):
        return self.residual_arr(x).ravel()

    def implied_correction(self, x, R):
        return self.P.pc_apply(R)

    def wall_omega(self, c):
        p2 = np.einsum("kmj,j->km", c, self.basis.eval(np.array([1.0]), 2)[0][self.idx])
        return -p2

    def strouhal(self, Om):
        return Om / np.pi

    def drag(self, x):
        return None


def make_backend(kind, size):
    return CoreBackend(size) if kind == "core" else MMSBackend(size)


# =============================================================== helpers
class Report:
    def __init__(self):
        self.rows = []

    def add(self, tag, status, msg):
        self.rows.append((tag, status, msg))
        print(f"  [{status}] {tag}: {msg}")

    def summary(self):
        print("\n" + "=" * 78 + "\nGAL_CHECKS SUMMARY")
        for tag, st, msg in self.rows:
            print(f"  {st:4s}  {tag:28s} {msg}")
        nf = sum(st == "FAIL" for _, st, _ in self.rows)
        ns = sum(st in ("SKIP", "INFO") for _, st, _ in self.rows)
        verdict = "GO" if nf == 0 else "NO-GO"
        print(f"  => {verdict}: {len(self.rows)-nf-ns} pass, {nf} fail, {ns} skip\n" + "=" * 78)
        return nf


def nrm(a):
    return float(np.linalg.norm(a))


def fit_decay(prof):
    """geometric fit on the trailing half of a nonneg profile; returns (rho, tail_rel)."""
    prof = np.asarray(prof, float)
    mx = prof.max() if prof.size else 0.0
    if mx == 0 or len(prof) < 3:
        return np.nan, np.nan
    n = len(prof)
    i0 = max(0, n - max(3, n // 2))
    y = prof[i0:]
    ok = y > 1e-300 * mx
    if ok.sum() < 2:
        return 0.0, 0.0
    sl = np.polyfit(np.arange(i0, n)[ok], np.log(y[ok]), 1)[0]
    rho = float(np.exp(sl))
    tail = prof[-1] * rho / (1 - rho) if rho < 1 else np.inf
    return rho, float(tail / mx)


def region_of_dofs(basis, idx, cuts):
    """region label per active dof by the midpoint of its owning element: wall r<cuts[0], near, far."""
    lab = []
    for j in idx:
        a, b = basis.elems[basis.elem_of(j)]
        r = 0.5 * (a + b)
        lab.append(0 if r < cuts[0] else (1 if r < cuts[1] else 2))
    return np.array(lab)


def added_radial(b1, idx1, b2, idx2):
    _, d = radial_map(b1, idx1, b2, idx2)
    mask = np.ones(len(idx2), bool)
    mask[d] = False
    return mask


# =============================================================== checks
def check_hist(rep, be, x, meta, a):
    hist = [float(h) for h in (meta.get("hist") or [])]
    if hist:
        viol = [i for i in range(1, len(hist)) if hist[i] > a.hist_slack * hist[i - 1]]
        rep.add("(a) history monotone", "PASS" if not viol else "FAIL",
                f"{len(hist)} steps {hist[0]:.2e} -> {hist[-1]:.2e}"
                + (f"; increases at steps {viol}" if viol else ""))
    else:
        rep.add("(a) history monotone", "SKIP", "no meta.hist in checkpoint")
    R = be.residual_vec(x)
    a._R_fresh = R
    r = nrm(R)
    rep.add("(a) final |R|", "PASS" if r <= a.res_tol else "FAIL",
            f"fresh |R| = {r:.3e} (tol {a.res_tol:.0e})" + (f", stored {hist[-1]:.3e}" if hist else ""))
    return r


def check_probe(rep, be, x, rc, a):
    c, Om = be.unpack(x)
    Rc = be.residual_full(c, Om)
    rc_full = nrm(Rc)
    fsize = be.refine(a.dp, a.dM, a.dK)
    t0 = time.time()
    bf = be.with_size(fsize)
    cf = prolong_c(c, be.basis, be.idx, bf.basis, bf.idx, bf.K, bf.M)
    Rf = bf.residual_full(cf, Om)
    print(f"    probe {be.size} -> {fsize}: fine residual in {time.time()-t0:.1f}s")
    K, M, Kf, Mf = be.K, be.M, bf.K, bf.M
    # masks on the fine array
    kk = np.abs(gf.kvec(Kf))[:, None, None]
    mm = np.abs(gf.mvec(Mf))[None, :, None]
    radd = added_radial(be.basis, be.idx, bf.basis, bf.idx)[None, None, :]
    added = (kk > K) | (mm > M) | radd
    Rc_on_f = prolong_c(Rc, be.basis, be.idx, bf.basis, bf.idx, Kf, Mf)
    ret_change = nrm(np.where(added, 0, Rf - Rc_on_f))
    r_add = nrm(np.where(added, Rf, 0))
    scale = max(rc_full, a.res_tol)
    # tables
    print(f"    |R_c| = {rc_full:.3e}   |R_f| = {nrm(Rf):.3e}   |R_f[added]| = {r_add:.3e}"
          f"   |R_f[retained]-R_c| = {ret_change:.3e}")
    print("     |k|   |R_f|      retained-m   added-m    added-radial(ret m)")
    for k in range(Kf + 1):
        sl = (kk[:, 0, 0] == k)
        Rk = Rf[sl]
        mret = (np.abs(gf.mvec(Mf)) <= M)[None, :, None]
        print(f"    {k:4d}  {nrm(Rk):.3e}  {nrm(np.where(mret & ~radd, Rk, 0)):.3e}"
              f"  {nrm(np.where(~mret, Rk, 0)):.3e}  {nrm(np.where(mret & radd, Rk, 0)):.3e}"
              + ("   <- added k" if k > K else ""))
    bands = sorted(set([0, max(1, M // 4), max(1, M // 2), M + 1, Mf + 1]))
    print("     m-band          |R_f|")
    for lo, hi in zip(bands[:-1], bands[1:]):
        sl = (np.abs(gf.mvec(Mf)) >= lo) & (np.abs(gf.mvec(Mf)) < hi)
        print(f"    [{lo:4d},{hi-1:4d}]     {nrm(Rf[:, sl]):.3e}" + ("   <- added m" if lo > M else ""))
    lab = region_of_dofs(bf.basis, bf.idx, a.regions)
    names = [f"wall r<{a.regions[0]:g}", f"near <{a.regions[1]:g}", "far"]
    print("     radial region      retained-dofs  added-dofs")
    for g in range(3):
        sel = (lab == g)[None, None, :]
        print(f"    {names[g]:18s}  {nrm(np.where(sel & ~radd, Rf, 0)):.3e}    {nrm(np.where(sel & radd, Rf, 0)):.3e}")
    ok1 = r_add <= a.probe_fac * scale
    rep.add("(b) probe added-mode |R|", "PASS" if ok1 else "FAIL",
            f"|R_f[added]| = {r_add:.2e} vs {a.probe_fac:g} x max(|R_c|, res_tol) = {a.probe_fac*scale:.2e}")
    ok2 = ret_change <= a.probe_fac * scale
    rep.add("(b) probe retained-mode shift", "PASS" if ok2 else "FAIL",
            f"|R_f[ret] - R_c| = {ret_change:.2e} (coarse evaluation {'exact' if ok2 else 'NOT exact: quadrature/aliasing?'})")
    d = bf.implied_correction(bf.pack(cf, Om), Rf)
    if d is None:
        rep.add("(b) probe implied correction", "SKIP", "no preconditioner available")
    else:
        dadd = nrm(np.where(added, d, 0))
        rel = dadd / max(nrm(c), 1e-300)
        rep.add("(b) probe implied correction", "PASS" if rel <= a.probe_tol else "FAIL",
                f"|P^-1 R_f [added]| / |c| = {rel:.2e} (tol {a.probe_tol:.0e})")


def check_decay(rep, be, x, a):
    c, _ = be.unpack(x)
    K, M = be.K, be.M
    pk = [nrm(c[[K - k, K + k]]) for k in range(K + 1)]
    pm = [nrm(c[:, [M - m, M + m]]) for m in range(M + 1)]
    for tag, prof in (("k", pk), ("m", pm)):
        rho, tail = fit_decay(prof)
        ok = np.isfinite(tail) and tail <= a.decay_tol
        rep.add(f"(c) decay in |{tag}|", "PASS" if ok else "FAIL",
                f"rho = {rho:.3f}, tail est. {tail:.2e} rel (tol {a.decay_tol:.0e}); last "
                f"{', '.join(f'{v:.1e}' for v in np.array(prof)[-3:] / max(max(prof), 1e-300))}")
    keys = dof_keys(be.basis)
    pos = {j: t for t, j in enumerate(be.idx)}
    worst = (0.0, None, np.nan)
    for e in range(len(be.basis.elems)):
        bub = sorted((keys[j][2], pos[j]) for j in be.idx if keys[j][0] == 'b' and keys[j][1] == e)
        if len(bub) < 3:
            continue
        prof = [nrm(c[..., t]) for _, t in bub]
        rho, tail = fit_decay(prof)
        tail_abs = tail * max(prof) / max(nrm(c), 1e-300)   # relative to the whole state
        if not np.isfinite(tail_abs) or tail_abs > worst[0] or worst[1] is None:
            if worst[1] is None or not np.isfinite(tail_abs) or tail_abs > worst[0]:
                worst = (tail_abs, e, rho)
        print(f"    elem {e:2d} [{be.basis.elems[e][0]:7.3f},{be.basis.elems[e][1]:7.3f}]  rho = {rho:.3f}"
              f"  tail/|c| = {tail_abs:.2e}")
    if worst[1] is None:
        rep.add("(c) decay in bubble degree", "SKIP", "fewer than 3 bubbles per element")
    else:
        ok = np.isfinite(worst[0]) and worst[0] <= a.decay_tol
        rep.add("(c) decay in bubble degree", "PASS" if ok else "FAIL",
                f"worst elem {worst[1]}: rho = {worst[2]:.3f}, tail/|c| = {worst[0]:.2e} (tol {a.decay_tol:.0e})")


def check_wall(rep, be, x, a, ref):
    c, _ = be.unpack(x)
    W = be.wall_omega(c)                                          # (2K+1, 2M+1)
    th = 2 * np.pi * np.arange(4 * be.M + 8) / (4 * be.M + 8)
    E = np.exp(1j * np.outer(gf.mvec(be.M), th))
    amp = [float(np.abs(W[be.K + k] @ E).max()) for k in range(be.K + 1)]
    print("     k   |omega_k|(wall)   reference   rel.diff")
    bad = []
    for k in range(1, len(ref) + 1):
        if k > be.K:
            rep.add(f"(d) wall |omega_{k}|", "SKIP", f"K = {be.K} < {k}")
            continue
        rd = abs(amp[k] - ref[k - 1]) / ref[k - 1]
        tol = a.wall_rtol[min(k - 1, len(a.wall_rtol) - 1)]
        print(f"    {k:2d}   {amp[k]:.4e}        {ref[k-1]:.3e}   {rd:.2e} (tol {tol:g})")
        rep.add(f"(d) wall |omega_{k}|", "PASS" if rd <= tol else "FAIL",
                f"{amp[k]:.3e} vs ref {ref[k-1]:.2e} (rel {rd:.1e}, tol {tol:g})")


def check_st_drag(rep, be, x, a, st_win, drag_win):
    _, Om = be.unpack(x)
    St = be.strouhal(Om)
    lo, hi = st_win
    ok = lo - a.st_tol <= St <= hi + a.st_tol
    rep.add("(e) St", "PASS" if ok else "FAIL", f"St = Omega/pi = {St:.6f} vs [{lo}, {hi}] +- {a.st_tol:g}")
    D = be.drag(x)
    if D is None:
        rep.add("(e) drag", "SKIP", "no drag hook")
    else:
        lo, hi = drag_win
        ok = lo - a.drag_tol <= D <= hi + a.drag_tol
        rep.add("(e) drag", "PASS" if ok else "FAIL", f"C_d = {D:.6f} vs [{lo}, {hi}] +- {a.drag_tol:g}")
    Ds = "n/a" if D is None else f"{D:.4f}"
    rep.add("(e) St/Cd ref", "INFO", f"St {St:.5f} vs ref [0.1390, <deg14 St>], C_d {Ds} vs [1.38, 1.47] (indicative, = 00_THEOREM; D-interval [1.36,1.47]; domain/resolution not settled, 252 2c)")


def check_fixS(rep, be, x, a):
    c, Om = be.unpack(x)
    ds = nrm(c - gf.S_apply(c)) / max(nrm(c), 1e-300)
    rep.add("(f) Fix(S) state", "PASS" if ds <= a.fixs_tol else "FAIL",
            f"|x - Sx|/|x| = {ds:.2e}; realness {gf.realness_defect(c):.1e}")
    R = be.residual_full(c, Om)
    anti = nrm(R - gf.S_apply(R)) / 2
    lim = max(a.fixs_tol * max(nrm(be.residual_full(np.zeros_like(c), Om)), 1.0), 1e-300)
    ok = anti <= max(a.fixs_res_fac * nrm(R), lim)
    rep.add("(f) Fix(S) residual", "PASS" if ok else "FAIL",
            f"|(I-P_S) R_full| = {anti:.2e}  (|R_full| = {nrm(R):.2e}); anti-symmetric part is invisible "
            f"to the Fix(S)-reduced solve")


# =============================================================== driver
def check_bands(rep, be, x, a):
    """informational: fresh residual split by |k| band, trace rows and phase (gal_core.diagnostics)."""
    if be.name != "core":
        rep.add("(g) residual by k-band", "SKIP", "core backend only"); return
    R = getattr(a, "_R_fresh", None)
    if R is None:
        R = be.residual_vec(x)
    d = be.gc.diagnostics(R, be.size)
    K = be.K
    bands = [(0, 0), (1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, K)]
    parts = []
    for lo, hi in bands:
        if lo > K:
            break
        hi = min(hi, K)
        v = np.sqrt(sum(d.get(f"k={k}", 0.0) ** 2 for k in range(lo, hi + 1)))
        parts.append(f"k{lo}" + (f"-{hi}" if hi != lo else "") + f"={v:.2e}")
    if "trace" in d: parts.append(f"trace={d['trace']:.2e}")
    if "phase" in d: parts.append(f"phase={d['phase']:.1e}")
    rep.add("(g) residual by k-band", "INFO", " ".join(parts))


def check_mem(rep):
    """informational: this process's peak RSS and the cgroup working set / limit."""
    hwm = "?"
    try:
        for ln in open("/proc/self/status"):
            if ln.startswith("VmHWM"):
                hwm = "%.2f GB" % (int(ln.split()[1]) / 2**20)
    except OSError:
        pass
    cg = ""
    for cur, mx in (("/sys/fs/cgroup/memory.current", "/sys/fs/cgroup/memory.max"),
                    ("/sys/fs/cgroup/memory/memory.usage_in_bytes", "/sys/fs/cgroup/memory/memory.limit_in_bytes")):
        try:
            u = int(open(cur).read()); lim = open(mx).read().strip()
            lim = "unlimited" if lim == "max" or int(lim) > 2**60 else "%.1f GB" % (int(lim) / 2**30)
            cg = f", cgroup {u/2**30:.2f} GB of {lim}"; break
        except (OSError, ValueError):
            continue
    rep.add("(h) memory", "INFO", f"gal_checks peak RSS {hwm}{cg}")


def run(x, meta, be, a):
    rep = Report()
    if a.backend == "core" if hasattr(a, "backend") else True:
        try:
            import gal_bc as _gb                          # v69 (326): refuse a row-convention mismatch (309 sec.1.4)
            _gb.check_meta_convention(meta or {}, "gal_checks")
        except ImportError:
            pass
    only = set(a.only.split(",")) if a.only else None
    want = lambda t: only is None or t in only
    rc = None
    if want("hist"):
        print("\n(a) residual history"); rc = check_hist(rep, be, x, meta, a)
    if want("probe"):
        print("\n(b) resolution probe"); check_probe(rep, be, x, rc, a)
    if want("decay"):
        print("\n(c) coefficient decay"); check_decay(rep, be, x, a)
    if want("wall"):
        print("\n(d) wall vorticity harmonics"); check_wall(rep, be, x, a, a.wall_ref)
    if want("stdrag"):
        print("\n(e) St, drag"); check_st_drag(rep, be, x, a, a.st_win, a.drag_win)
    if want("fixS"):
        print("\n(f) Fix(S)"); check_fixS(rep, be, x, a)
    if want("bands"):
        print("\n(g) residual by k-band"); check_bands(rep, be, x, a)
    if want("mem"):
        print("\n(h) memory"); check_mem(rep)
    rep.nfail = rep.summary()
    return rep


def floats(s):
    return [float(v) for v in s.split(",")]


def parser():
    ap = argparse.ArgumentParser(description="go/no-go checks on a converged Galerkin orbit")
    ap.add_argument("xbar", nargs="?", help="checkpoint npz (x, meta)")
    ap.add_argument("--backend", default="core", choices=["core", "mms"])
    ap.add_argument("--size", help="core: E,p,M,K ; mms: p,M,K  (default: meta.size)")
    ap.add_argument("--only", help="comma list of hist,probe,decay,wall,stdrag,fixS,bands,mem")
    ap.add_argument("--res-tol", type=float, default=1e-10, help="(a) final |R| threshold")
    ap.add_argument("--hist-slack", type=float, default=1.0, help="(a) allowed |R_i|/|R_{i-1}| (1 = monotone)")
    ap.add_argument("--dp", type=int, default=2); ap.add_argument("--dM", type=int, default=8)
    ap.add_argument("--dK", type=int, default=2)
    ap.add_argument("--probe-fac", type=float, default=10.0, help="(b) added/shift residual vs max(|R_c|,res_tol)")
    ap.add_argument("--probe-tol", type=float, default=1e-8, help="(b) implied added correction / |c|")
    ap.add_argument("--regions", type=floats, default=[2.0, 20.0], help="(b) radial region cuts r_wall,r_near")
    ap.add_argument("--decay-tol", type=float, default=1e-10, help="(c) tail estimate relative threshold")
    ap.add_argument("--wall-ref", type=floats, default=FF_WALL, help="(d) |omega_k| k=1..")
    ap.add_argument("--wall-rtol", type=floats, default=[0.02, 0.1, 0.3, 0.5], help="(d) per-k rel tol")
    ap.add_argument("--st-win", type=floats, default=list(FF_ST)); ap.add_argument("--st-tol", type=float, default=0.0)
    ap.add_argument("--drag-win", type=floats, default=list(FF_DRAG)); ap.add_argument("--drag-tol", type=float, default=0.0)
    ap.add_argument("--fixs-tol", type=float, default=1e-12, help="(f) state defect / operator-scale floor")
    ap.add_argument("--fixs-res-fac", type=float, default=1e-3, help="(f) anti-symmetric residual vs |R_full|")
    ap.add_argument("--selftest", action="store_true", help="MMS backend end-to-end (expected all PASS)")
    return ap


def selftest(a):
    """Solve the MMS problem at (p,M,K) = (12,6,5), checkpoint it like gal_newton, run every check with
    references taken from the exact psi* (wall) and the MMS Omega (St)."""
    import tempfile, gal_mms
    size = "12,6,5"
    be = MMSBackend(size)
    psi = MMSBackend._fun['psi']
    c0 = gf.P_S(gal_mms.project_exact(be.P, psi))
    c, hist = be.P.solve(c0, tol=1e-13)
    x = be.pack(c, be.P.Omega)
    path = os.path.join(tempfile.mkdtemp(), "mms_xbar.npz")
    np.savez(path, x=x, meta=json.dumps(dict(size=size, hist=hist)))
    # exact wall |omega_k| of the S-symmetrised psi*: from the fine projection (p=16, M=K=12)
    bx = MMSBackend("16,12,12")
    ce = gf.P_S(gal_mms.project_exact(bx.P, psi))
    W = bx.wall_omega(ce)
    th = 2 * np.pi * np.arange(64) / 64
    Em = np.exp(1j * np.outer(gf.mvec(bx.M), th))
    ref = [float(np.abs(W[bx.K + k] @ Em).max()) for k in range(1, 5)]
    St = be.P.Omega / np.pi
    a.backend, a.size, a.xbar = "mms", size, path
    a.wall_ref, a.wall_rtol = ref, [5e-2, 5e-2, 5e-2, 0.3]   # (12,6,5) wall error ~3e-2 at k=1
    a.st_win, a.res_tol, a.decay_tol, a.probe_tol = [St, St], 1e-12, 1e-2, 1e-2
    a.fixs_res_fac = 1e-6
    print(f"[selftest] MMS xbar at {size}: Newton hist {['%.1e' % h for h in hist]}  -> {path}")
    x, meta = load(path)
    rep = run(x, meta, be, a)
    # expectations: the MMS orbit at (12,6,5) is deliberately under-resolved (psi* error ~1e-4), so the
    # probe's added-mode and implied-correction rows MUST fire (detection test); everything else passes.
    expect_fail = {"(b) probe added-mode |R|"}
    got_fail = {t for t, st, _ in rep.rows if st == "FAIL"}
    # validate the implied correction against the true fine-minus-coarse solution on the added modes
    bf = MMSBackend(be.refine(a.dp, a.dM, a.dK))
    cf0 = prolong_c(c, be.basis, be.idx, bf.basis, bf.idx, bf.K, bf.M)
    cf, _ = bf.P.solve(cf0, tol=1e-13)
    d_true = cf - cf0
    d_est = bf.P.pc_apply(bf.P.residual(cf0))
    ratio = nrm(d_est) / nrm(d_true)
    print(f"[selftest] implied correction |P^-1 R_f| = {nrm(d_est):.2e} vs true |c_f - Pc| = {nrm(d_true):.2e}"
          f" (ratio {ratio:.2f})")
    ok = got_fail == expect_fail and 0.3 < ratio < 3
    print(f"[selftest] {'OK' if ok else 'MISMATCH'}: FAIL set {sorted(got_fail)} (expected {sorted(expect_fail)})")
    return 0 if ok else 1


def load(path):
    if not os.path.exists(path):
        raise SystemExit(f"[gal_checks] checkpoint not found: {path}")
    z = np.load(path, allow_pickle=False)
    if "x" not in z.files:
        raise SystemExit(f"[gal_checks] {path} has no key 'x' (keys {z.files}); a raw seed (key c) must go "
                         "through gal_bc.py seed2x first")
    x = z["x"].copy()
    meta = {}
    if "meta" in z.files:
        try:
            meta = json.loads(str(z["meta"]))
        except ValueError as e:
            print(f"[gal_checks] WARNING: unreadable meta in {path} ({e}); ignoring")
    return x, meta


def size_of(size):
    """Canonical gal_core.size_str (API.md SIZE SPEC) from a string, a parse_size/size_meta dict, or its json."""
    if isinstance(size, str) and size.strip().startswith("{"):
        size = json.loads(size)
    try:
        import gal_core as gc
        return gc.size_str(size)
    except ImportError:
        pass
    if isinstance(size, dict):
        return ",".join(str(int(size[k])) for k in ("elems", "p", "M", "K"))
    return ",".join(s.strip() for s in str(size).split(",")[:4])


def main(argv=None):
    a = parser().parse_args(argv)
    if a.selftest:
        return selftest(a)
    if not a.xbar:
        parser().error("xbar checkpoint required (or --selftest)")
    x, meta = load(a.xbar)
    size = a.size or meta.get("size")
    if not size:
        raise SystemExit("--size required (no meta.size)")
    if a.backend == "core":
        size = size_of(size)
        if a.size and meta.get("size") and size_of(meta["size"]) != size:
            raise SystemExit(f"[gal_checks] --size {size} disagrees with checkpoint meta.size {size_of(meta['size'])}")
        if "Re" in meta and abs(float(meta["Re"]) - float(os.environ.get("GAL_RE", "65"))) > 1e-12:
            raise SystemExit(f"[gal_checks] checkpoint Re {meta['Re']} != GAL_RE {os.environ.get('GAL_RE', '65')}")
    if meta.get("dtn_anchor") is not None:      # evaluate row B with the SAME frozen DtN Omega anchor as the solve
        import gal_bc
        gal_bc.set_dtn_anchor(float(meta["dtn_anchor"]))
        print(f"[gal_checks] DtN Omega anchor frozen at {float(meta['dtn_anchor'])} (checkpoint meta)")
    be = make_backend(a.backend, size)
    x = be.validate(x)
    print(f"[gal_checks] {a.xbar}  backend={be.name}  size={size}  len(x)={len(x)}")
    return 1 if run(x, meta, be, a).nfail else 0


# ------------------------------------------------------------------ v90 enrichment check (ENRICH_SPEC §3 P10)
def check_enrich(rep, basis, nsamp=2000):
    """enriched basis: certified sup bounds exist for every enriched element and dominate samples; quadrature
    remainder (P2 qerr_bound) is reported.  No-op (no entry) when the basis is not enriched."""
    if getattr(basis, "enrich", None) is None:
        return
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import dd_bounds as DB
    import defect_dd as DD
    try:
        msg = DB.sec_enrich(basis, nsamp=nsamp)
        B = DB.cert_enrich_bounds(basis)
        q = []
        for e in B:
            try:
                q.append(DD.enrich_qerr(basis, e))
            except RuntimeError as ex:
                rep.add("enrich", "WARN", str(ex)); q = None; break
        msg += "; %d enriched elements; max sup|W''''| = %.3e" % (len(B), max(v[4] for v in B.values()) if B else 0)
        if q:
            msg += "; max qerr = %.3e" % max(q)
        rep.add("enrich", "PASS", msg)
    except AssertionError as ex:
        rep.add("enrich", "FAIL", "sup bound violated: %r" % (ex.args,))



if __name__ == "__main__":
    sys.exit(main())

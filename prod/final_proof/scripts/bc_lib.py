"""bc_lib -- doc 123 (bordered core): exact assembly of the bordered harmonic-balance Jacobian
J_b = [[A, u], [phi^T, 0]] about a converged gal orbit x (packed Fix(S) layout of gal_core/gal_newton),
harmonic-group maps, and the linear-algebra probes used by bc_svd.py.

A is assembled with gal_pc.PackedBandedPC._assemble at bm = 2M (NO band truncation, closure rows inside
gal_jac.block), i.e. the exact packed field Jacobian; checked against gal_jac.jac_action on random vectors.
"""
import os, sys, json, time
import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "gal"))
import gal_core as gc      # noqa: E402
import gal_jac as J        # noqa: E402
import gal_pc as gp        # noqa: E402
import gal_fourier as gf   # noqa: E402


def load_orbit(path, size=None, Re=65.0):
    d = np.load(path, allow_pickle=True)
    meta = json.loads(str(d["meta"])) if "meta" in d.files else {}
    size = size or gc.size_str(meta["size"])
    gc.set_re(Re)
    try:
        import gal_bc
        if meta.get("dtn_anchor") is not None and hasattr(gal_bc, "set_dtn_anchor"):
            gal_bc.set_dtn_anchor(meta["dtn_anchor"])
    except Exception:
        pass
    x = np.asarray(d["x"], float)
    c, Om = gc.unpack_x(x, size)
    gc.set_phase_ref(size, c)            # phase row transversal to the orbit's own translation mode
    return x, gc.size_str(size), meta


def assemble(x, size):
    """Exact bordered Jacobian (dense ndarray, N+1) + |k| of every row/col (-1 for the border)."""
    C = gc._core_for(size)
    c, Om = gc.unpack_x(x, size)
    K, M, n = C.K, C.M, C.n
    ob = gp.PackedBandedPC.__new__(gp.PackedBandedPC)
    ob.bm, ob.trace = 2 * M, "full"
    ob._maps = gp._pack_maps(K, M)
    A, Aoff = ob._assemble(C, c, Om)
    assert Aoff.nnz == 0
    am, ak = gp._slot_order(ob._maps[0], K, M)
    kk = np.repeat(ak, n)
    mm = np.repeat(am, n)
    u, phi = J.border(x, size)
    N = A.shape[0]
    Jb = np.zeros((N + 1, N + 1))
    Jb[:N, :N] = A.toarray()
    Jb[:N, N] = u
    Jb[N, :N] = phi
    return Jb, np.concatenate([kk, [-1]]), np.concatenate([mm, [-1]])


def check_assembly(Jb, x, size, nv=2, seed=0):
    rng = np.random.default_rng(seed)
    errs = []
    for _ in range(nv):
        v = rng.standard_normal(Jb.shape[0])
        a = J.jac_action(x, v, size)
        errs.append(np.linalg.norm(Jb @ v - a) / np.linalg.norm(a))
    return max(errs)


def translation(x, size):
    """t = d_tau c (packed), Omega component 0."""
    C = gc._core_for(size)
    c, Om = gc.unpack_x(x, size)
    t = gf.d_tau(c, 1.0)
    return np.concatenate([gf.pack(t, -1).ravel().real, [0.0]])


def amp_vector(x, size):
    """Landau amplitude scaling d/dlnA:  c_k -> |k| c_k (k != 0), c_0 -> 0 (mean-flow part is 2A^2-driven;
    supplied separately by dx/dRe), Omega 0."""
    C = gc._core_for(size)
    c, Om = gc.unpack_x(x, size)
    kv = np.abs(gf.kvec(C.K)).reshape(-1, 1, 1)
    return np.concatenate([gf.pack(c * kv, -1).ravel().real, [0.0]])


def dR_dRe(x, size, h=0.05, Re=65.0):
    out = []
    for s in (+1, -1):
        gc.set_re(Re + s * h)
        c, _ = gc.unpack_x(x, size)
        gc.set_phase_ref(size, _REF[size])
        out.append(gc.residual(x, size))
    gc.set_re(Re)
    gc.set_phase_ref(size, _REF[size])
    return (out[0] - out[1]) / (2 * h)


_REF = {}


def remember_ref(x, size):
    _REF[size] = gc.unpack_x(x, size)[0]


def group_index(kk, groups):
    """groups: list of lists of |k| (border -1 goes with the group containing 1)."""
    idx = []
    for g in groups:
        g2 = list(g) + ([-1] if 1 in g else [])
        idx.append(np.nonzero(np.isin(kk, g2))[0])
    return idx


def block_jacobi(Jb, idx):
    """P = blockdiag(Jb[I_g, I_g]); returns (spectral radius of I - P^-1 Jb, ||P^-1 (Jb-P)||_2,
    max_g ||Jb_gg^-1||_2, per-group ||inv||)."""
    N = Jb.shape[0]
    PinvOff = np.zeros_like(Jb)
    ninv = []
    for I in idx:
        B = Jb[np.ix_(I, I)]
        lu = sla.lu_factor(B)
        off = Jb[I].copy()
        off[:, I] = 0.0
        PinvOff[I] = sla.lu_solve(lu, off)
        s = sla.svdvals(B)
        ninv.append(1.0 / s[-1])
    ev = np.linalg.eigvals(PinvOff)
    rho = float(np.max(np.abs(ev)))
    nrm = float(sla.norm(PinvOff, 2))
    return rho, nrm, ninv

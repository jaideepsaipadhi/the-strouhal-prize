"""P4 (ENRICH_SPEC v90) tests: Core with enrichment.  python3 -m pytest enrich_work/P4/tests -q"""
import os, sys, importlib.util
H = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.dirname(H); REF = os.path.join(GAL, "tests", "enrich_ref", "gal")  # v91
sys.path[:0] = [H, GAL]
import numpy as np
import gal_fourier as gf
import importlib.util as _iu
_ls = _iu.spec_from_file_location("gal_core_ref", os.path.join(REF, "gal_core.py")); live = _iu.module_from_spec(_ls); _ls.loader.exec_module(live)
from gal_basis import RadialBasis
from stub_basis import StubEnrBasis

_sp = importlib.util.spec_from_file_location("gal_core_P4", os.path.join(GAL, "gal_core.py"))
p4 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(p4)

NU = 2.0 / 65
EL = [(1, 2), (2, 4), (4, 20), (20, 36), (36, 52)]
P = 7
K, M = 2, 2
OM = 0.83


def _basis():
    return StubEnrBasis(EL, P, r_e=4.0, kap={1: 0.42, 2: 0.84 + 0.01j})


def _rand_c(n, scale=1e-2, seed=0, enr=None):
    g = np.random.default_rng(seed)
    c = (g.standard_normal((2 * K + 1, 2 * M + 1, n)) + 1j * g.standard_normal((2 * K + 1, 2 * M + 1, n))) * scale
    c = gf.P_S(gf.make_real(c), -1)
    return c


def test_enriched_set_and_mask():
    b = _basis()
    assert b.enr_elems == [2, 3] and b.n_enr == 2 * (P - 5)
    C = p4.Core(b, K, M, nu=NU, use_bc_rows=False)
    mk = C.enr_mask
    assert mk.shape == (K + 1, b.n) and mk[:, b.n_poly:].all() and not mk[:, :b.n_poly].any()
    assert np.all(C.pa[:, C.enr_slice] == 0) and np.all(C.pb[:, C.enr_slice] == 0)


def test_off_bit_identical():
    """no enrichment => P4 Core residual/test_fields bit-identical to live (bc rows on and off)."""
    b = RadialBasis(EL, P)
    c = _rand_c(b.n)
    for bc in (False, True):
        R0 = live.Core(b, K, M, nu=NU, use_bc_rows=bc).residual(c, OM)
        R1 = p4.Core(b, K, M, nu=NU, use_bc_rows=bc).residual(c, OM)
        assert np.array_equal(R0, R1)
    r = np.linspace(1.1, 50, 7)
    a0 = live.Core(b, K, M, nu=NU).test_fields(r); a1 = p4.Core(b, K, M, nu=NU).test_fields(r)
    assert all(np.array_equal(x, y) for x, y in zip(a0, a1))


def test_zero_enr_matches_poly():
    """zero enrichment coefficients => poly rows equal the non-enriched residual (acceptance 7)."""
    b = _basis()
    c = _rand_c(b.n); c[:, :, b.n_poly:] = 0
    Re = p4.Core(b, K, M, nu=NU, use_bc_rows=False).residual(c, OM)
    Rp = live.Core(b.pb, K, M, nu=NU, use_bc_rows=False).residual(c[:, :, :b.n_poly], OM)
    assert np.max(abs(Re[:, :, :b.n_poly] - Rp)) <= 1e-13 * np.max(abs(Rp))


def test_k0_identity_and_reality():
    """k=0 enr rows = c (acceptance 6); R[-k,-m] = conj R[k,m]; P_S invariance."""
    b = _basis()
    C = p4.Core(b, K, M, nu=NU, use_bc_rows=False)
    c = _rand_c(b.n, seed=3)
    R = C.residual(c, OM)
    assert np.array_equal(R[K, :, C.enr_slice], c[K, :, C.enr_slice])
    assert gf.realness_defect(R) <= 1e-13 * np.max(abs(R))
    assert np.max(abs(gf.P_S(R, -1) - R)) <= 1e-13 * np.max(abs(R))
    # poly rows / k != 0 enr rows depend on the enrichment content of c
    c2 = c.copy(); c2[K + 1, :, C.enr_slice] *= 2; c2[K - 1, :, C.enr_slice] *= 2
    assert np.max(abs(C.residual(c2, OM)[K + 1] - R[K + 1])) > 1e-6


def _phys_forcing(b, c, base_m, nu, Om):
    """Independent velocity-form momentum of psi = sum c phi_{k,j}(r) e^{ik tau} e^{im th}, on a grid."""
    def f(T, TH, RR):
        r = RR[0, 0]
        ps = np.zeros((4, 3) + T.shape, complex)   # d_r^d, d_theta^a (a=0..2)
        E = [np.stack([b.eval(r, d, k) for k in range(-K, K + 1)]) for d in range(4)]
        for ik, k in enumerate(range(-K, K + 1)):
            for im_, m in enumerate(range(-M, M + 1)):
                ph = np.exp(1j * (k * T + m * TH))
                for d in range(4):
                    v = (E[d][ik] @ c[ik, im_])[None, None, :] * ph
                    for a in range(3):
                        ps[d, a] += (1j * m) ** a * v
        ps = ps.real
        # time derivative fields
        p_t = np.zeros((2,) + T.shape, complex)   # psi_t_theta, psi_t_r
        for ik, k in enumerate(range(-K, K + 1)):
            for im_, m in enumerate(range(-M, M + 1)):
                ph = np.exp(1j * (k * T + m * TH)) * 1j * k
                p_t[0] += 1j * m * (E[0][ik] @ c[ik, im_])[None, None] * ph
                p_t[1] += (E[1][ik] @ c[ik, im_])[None, None] * ph
        p_t = p_t.real
        R_ = RR
        ur, ut = ps[0, 1] / R_, -ps[1, 0]
        zeta = -(ps[2, 0] + ps[1, 0] / R_ + ps[0, 2] / R_ ** 2)
        # zeta_theta and zeta_r
        p3 = np.zeros((4, 4) + T.shape, complex)
        for ik, k in enumerate(range(-K, K + 1)):
            for im_, m in enumerate(range(-M, M + 1)):
                ph = np.exp(1j * (k * T + m * TH))
                for d in range(4):
                    v = (E[d][ik] @ c[ik, im_])[None, None, :] * ph
                    for a in range(4):
                        p3[d, a] += (1j * m) ** a * v
        p3 = p3.real
        z_th = -(p3[2, 1] + p3[1, 1] / R_ + p3[0, 3] / R_ ** 2)
        z_r = -(p3[3, 0] + p3[2, 0] / R_ - p3[1, 0] / R_ ** 2 + p3[1, 2] / R_ ** 2 - 2 * p3[0, 2] / R_ ** 3)
        Fr = Om * p_t[0] / R_ - zeta * ut + nu * z_th / R_
        Ft = -Om * p_t[1] + zeta * ur - nu * z_r
        return Fr, Ft
    return f


def test_manufactured_consistency():
    """psi* with nonzero enrichment content (k=+-1,+-2) + poly content; forcing = its momentum computed
    independently on a physical grid => Galerkin residual ~ 0 on all active rows."""
    b = _basis()
    C = p4.Core(b, K, M, nu=NU, use_bc_rows=False, base=False)
    c = np.zeros((2 * K + 1, 2 * M + 1, b.n), complex)
    g = np.random.default_rng(7)
    c[K + 1, M + 1, b.n_poly:] = g.standard_normal(b.n_enr) * 0.3
    c[K + 2, M + 2, b.n_poly] = 0.2j
    c[K + 1, M - 1, 3] = 0.1
    c = gf.P_S(gf.make_real(c), -1)
    c[K, :, b.n_poly:] = 0
    f = _phys_forcing(b, c, None, NU, OM)
    R = C.residual(c, OM, f=f)
    lin = C.residual(c, OM)        # scale reference
    act = np.ones(R.shape, bool); act[K, :, C.enr_slice] = False
    assert np.max(abs(R[act])) <= 1e-10 * np.max(abs(lin)), np.max(abs(R[act])) / np.max(abs(lin))
    assert np.max(abs(R[K + 1, :, C.enr_slice])) < np.max(abs(lin))  # enr rows tested


if __name__ == "__main__":
    for k, v in list(globals().items()):
        if k.startswith("test_"):
            v(); print("ok", k)

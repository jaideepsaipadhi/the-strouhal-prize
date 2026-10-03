#!/usr/bin/env python3
"""seed_domain.py -- transfer a gal_core packed seed between OUTER RADII (v63).

    python3 seed_domain.py IN.npz R_in OUT.npz R_out SIZE_OUT [--taper L] [--ext const|decay]

Why: gal_newton.prolong_gal builds src and dst Cores through gal_core._core_for, whose mesh uses the single
module-global RDOM = env GAL_R.  A seed solved at GAL_R=200 handed to a GAL_R=300 run is therefore unpacked on
the WRONG mesh ([1,300] instead of [1,200]) and silently misinterpreted.  This script builds both radial bases
with explicit radii (same construction as gal_core.make_elems / make_basis, incl. the lift element and
LIFT_DELTA), so nothing depends on GAL_R.

What psi is (gal_bc sec.1): psi_tot = f(r) sin th + psi_gal, f = r - 2 + 1/r (no-slip base, analytic in r, valid on
any domain).  The far-field closure acts on the TOTAL trace; the Galerkin part psi_gal tends, outside the wake, to
an r-independent per-mode level (the +2 sin th of the base correction, and the Oseen wake-flux "source" part
psi ~ (D/2pi)*theta-step, also r-independent per m), plus potential parts a r^-|m| that decay.  Consistent with that
and with the 0F swirl edge (psi_0'(R) = 0):
  EXTENSION (default 'const'):  for r in (R_in, R_out]
      psi_ext(r) = psi(R_in) + chi((r-R_in)/L) * [psi'(R_in) t + psi''(R_in) t^2 / 2],   t = r - R_in,
  chi = 1 - (10 s^3 - 15 s^4 + 6 s^5) on [0,1] (C^2 at both ends), 0 beyond: a C^2 taper of the Taylor-2 jet
  onto the closure-consistent constant level (psi_r, psi_rr -> 0, so the 0F row R psi_0'(R) = 0 and row A's
  |m| psi = source part are what the extension carries).  L = --taper (default (R_out - R_in)/2).
  'decay': same, but the k != 0 harmonics additionally get the factor (R_in/r)^{1/2} * ... (smooth, C^2) -- kept
  as an option for diagnosis.
Fit: weighted least squares on the destination Gauss points matching psi, psi', psi'' (weight sqrt(r w)), exactly
as gal_newton.radial_transfer.  Then gf.resize (K, M), make_real, P_S, pack.  Omega carried.
Output npz: x, meta (json: size = gal_core.size_meta, size_spec, n_radial, Re, R = R_out, note) -- the format
gal_newton.load_checkpoint reads.  R_out == R_in is allowed (pure size change on fixed radius).
"""
import argparse, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gal_core as gc
import gal_fourier as gf
from gal_basis import RadialBasis, uniform_geometric


def basis_R(size, R):
    """RadialBasis of a uniform size spec on [1, R] (gal_core.make_basis with RDOM := R)."""
    d = gc.parse_size(size)
    if d["layout"] in gc.LAYOUTS:
        if abs(R - 100.0) > 0:
            raise ValueError("doc80 layouts are defined on [1,100] only")
        return RadialBasis.from_layout(d["layout"], delta=gc.LIFT_DELTA if d["lift"] else None), d
    E, p = d["elems"], d["p"]
    if not d["lift"]:
        return RadialBasis(uniform_geometric(E, R), p), d
    el = uniform_geometric(E, R - gc.LIFT_DELTA) + [(R - gc.LIFT_DELTA, R)]
    return RadialBasis(el, [p] * E + [5] * (len(el) - E)), d


def _chi(s, d):
    """C^2 taper 1 - smoothstep5 on [0,1], its d-th derivative in s (0 for s >= 1)."""
    s = np.clip(s, 0.0, 1.0)
    if d == 0:
        v = 1 - (10 * s**3 - 15 * s**4 + 6 * s**5)
    elif d == 1:
        v = -30 * s**2 * (1 - s)**2
    else:
        v = -60 * s * (1 - s) * (1 - 2 * s)
    return v


def extension(j0, j1, j2, r, R_in, L):
    """j0,j1,j2: (..., ) jets at R_in.  returns [e, e', e''] each (len(r), ...)."""
    t = (r - R_in)[:, None]
    s = t / L
    c0, c1, c2 = _chi(s, 0), _chi(s, 1) / L, _chi(s, 2) / L**2
    P, P1, P2 = j1 * t + 0.5 * j2 * t**2, j1 + j2 * t, j2 + 0 * t
    return [j0 + c0 * P, c1 * P + c0 * P1, c2 * P + 2 * c1 * P1 + c0 * P2]


def transfer(c, b1, R_in, b2, R_out, L=None, ext="const", K=None):
    """c: (2K+1, 2M+1, n1) on b1 ([1,R_in]) -> (2K+1, 2M+1, n2) on b2 ([1,R_out])."""
    sh = c.shape[:-1]
    C = c.reshape(-1, c.shape[-1]).T                      # (n1, modes)
    rq, wq = b2.quad(max(b1.deg, b2.deg) + 4)
    w = np.sqrt(wq * rq)[:, None]
    inside = rq <= R_in
    G = [np.zeros((len(rq), C.shape[1]), complex) for _ in range(3)]
    for d in range(3):
        if inside.any():
            G[d][inside] = b1.eval(rq[inside], d) @ C
    if (~inside).any():
        L = L or 0.5 * (R_out - R_in)
        jet = [(b1.eval(np.array([R_in]), d) @ C)[0] for d in range(3)]
        E = extension(*jet, rq[~inside], R_in, L)
        if ext == "decay" and K is not None:       # k != 0: extra smooth factor g = (R_in/r)^(1/2), C^inf
            kk = np.repeat(np.arange(-K, K + 1), sh[1])
            on = (kk != 0)[None, :]
            rr = rq[~inside][:, None]
            g0 = np.sqrt(R_in / rr); g1 = -0.5 * g0 / rr; g2 = 0.75 * g0 / rr**2
            E = [np.where(on, E[0] * g0, E[0]), np.where(on, E[1] * g0 + E[0] * g1, E[1]),
                 np.where(on, E[2] * g0 + 2 * E[1] * g1 + E[0] * g2, E[2])]
        for d in range(3):
            G[d][~inside] = E[d]
    A = np.vstack([w * b2.eval(rq, d) for d in range(3)])
    B = np.vstack([w * G[d] for d in range(3)])
    X = np.linalg.lstsq(A, B, rcond=None)[0]               # (n2, modes)
    return X.T.reshape(sh + (b2.n,))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("inp"); ap.add_argument("R_in", type=float)
    ap.add_argument("out"); ap.add_argument("R_out", type=float)
    ap.add_argument("size_out")
    ap.add_argument("--size-in", default=None, help="override seed meta size")
    ap.add_argument("--taper", type=float, default=None, help="taper length L (default (R_out-R_in)/2)")
    ap.add_argument("--ext", default="const", choices=("const", "decay"))
    a = ap.parse_args(argv)
    with np.load(a.inp, allow_pickle=False) as z:
        x = z["x"].astype(float)
        meta = json.loads(str(z["meta"])) if "meta" in z.files else {}
    if "R" in meta and abs(float(meta["R"]) - a.R_in) > 1e-12:
        sys.exit(f"seed meta R = {meta['R']} != R_in = {a.R_in}")
    src = a.size_in or meta.get("size")
    if src is None:
        sys.exit("seed has no meta.size; pass --size-in")
    b1, d1 = basis_R(src, a.R_in)
    b2, d2 = basis_R(a.size_out, a.R_out)
    n1x = gf.fixS_dim(d1["K"], d1["M"], -1) * b1.n + 1
    if len(x) != n1x:
        sys.exit(f"len(x) = {len(x)} != {n1x} for size {gc.size_str(src)} on [1,{a.R_in}] (wrong R_in or size?)")
    c = gf.unpack(x[:-1].reshape(-1, b1.n), d1["K"], d1["M"], parity=-1)
    Om = float(x[-1])
    c = gf.resize(c, d2["K"], d2["M"])
    c = transfer(c, b1, a.R_in, b2, a.R_out, a.taper, a.ext, d2["K"])
    c = gf.P_S(gf.make_real(c), -1)
    xo = np.concatenate([gf.pack(c, -1).ravel(), [Om]]).real
    # self-check: re-evaluate on the overlap
    rr = np.linspace(1.0, min(a.R_in, a.R_out), 400)
    c1 = gf.resize(gf.unpack(x[:-1].reshape(-1, b1.n), d1["K"], d1["M"], parity=-1), d2["K"], d2["M"])
    e = [np.max(abs(np.tensordot(c, b2.eval(rr, d), ([2], [1])) - np.tensordot(c1, b1.eval(rr, d), ([2], [1]))))
         for d in range(3)]
    sc = max(np.max(abs(np.tensordot(c1, b1.eval(rr, 0), ([2], [1])))), 1e-300)
    spec = gc.size_str(a.size_out)
    mo = dict(size=gc.size_meta(a.size_out), size_spec=spec, n_radial=int(b2.n),
              Re=float(meta.get("Re", 65.0)), R=float(a.R_out), seed=a.inp,
              note=f"seed_domain v63: {gc.size_str(src)} on [1,{a.R_in:g}] -> {spec} on [1,{a.R_out:g}], "
                   f"ext={a.ext} taper={a.taper or 0.5*(a.R_out-a.R_in):g}; overlap max err psi/psi'/psi'' "
                   f"{e[0]:.2e}/{e[1]:.2e}/{e[2]:.2e} (max|psi| {sc:.2e})")
    np.savez(a.out, x=xo, meta=json.dumps(mo))
    print(mo["note"]); print(f"wrote {a.out}  len(x) = {len(xo)}  Omega = {Om:.10f}")


if __name__ == "__main__":
    main()

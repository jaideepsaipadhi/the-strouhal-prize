"""jcheck.py — Jacobian vs residual consistency at a checkpoint (v64).
usage: GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN python3 jcheck.py CKPT.npz SIZE
Prints rel err of J·v vs central FD of F for: Omega direction, random directions (all / per harmonic k),
and the residual-direction v = -R (closest proxy to the Newton step), at several h.
A healthy run shows ~1e-8..1e-11 everywhere; an O(1e-3..1) error in one block names the inconsistent term."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_newton as gn, gal_core as gc, gal_jac as gj
ck, S = sys.argv[1], sys.argv[2]
gn.set_re(float(os.environ.get("GAL_RE", "65")))
x, meta, arr = gn.load_checkpoint(ck, arrays=True)
gc.set_phase_ref(S, gc.unpack_x(arr.get("xref", x), S)[0])
F = lambda y: gc.residual(y, S)
R0 = F(x); nx = np.linalg.norm(x[:-1])
print(f"ckpt {ck} size {S} |R| {np.linalg.norm(R0):.4e} |x| {nx:.3e} Om {x[-1]:.10f}", flush=True)
rng = np.random.default_rng(0)

def test(name, v):
    nv = np.linalg.norm(v)
    if not np.isfinite(nv) or nv == 0: print(f"{name:28s} (zero direction, skipped)"); return
    v = v / nv; Jv = gj.jac_action(x, v, S); out = []
    for h in (1e-4, 1e-6, 1e-8):
        hh = h * max(nx, 1.0)
        fd = (F(x + hh * v) - F(x - hh * v)) / (2 * hh)
        out.append(np.linalg.norm(Jv - fd) / max(np.linalg.norm(fd), 1e-300))
    print(f"{name:28s} rel err h=1e-4 {out[0]:.2e}  1e-6 {out[1]:.2e}  1e-8 {out[2]:.2e}  |Jv| {np.linalg.norm(Jv):.3e}", flush=True)
    return out

v = np.zeros_like(x); v[-1] = 1; test("Omega", v)
for i in range(2):
    v = rng.standard_normal(x.size); v[-1] = 0; test(f"random field {i}", v)
v = -R0.copy(); v = v[:x.size] if v.size >= x.size else np.concatenate([v, np.zeros(x.size - v.size)]); test("residual dir", v)
# v93 zone (ZONE_SPEC sec.11 item 4): packing via Core.zone when on
_Z = getattr(gc._core_for(S), "zone", None)
_pk = (lambda dc: np.concatenate([np.asarray(_Z.pack(dc)).real, [0.0]])) if _Z is not None else (lambda dc: np.asarray(gc.pack_x(dc, 0.0)).real)
# per-harmonic: perturb only coefficients of one k (via pack/unpack)
c, Om = gc.unpack_x(x, S)
c = np.asarray(c)
kax = [ax for ax, n in enumerate(c.shape) if n in (2 * int(S.split(',')[3]) + 1, int(S.split(',')[3]) + 1)]
print("coef shape", c.shape, "harmonic axis guess", kax, flush=True)
if kax:
    ax = kax[-1]
    for k in range(c.shape[ax]):
        dc = np.zeros_like(c); sl = [slice(None)] * c.ndim; sl[ax] = k
        dc[tuple(sl)] = rng.standard_normal(dc[tuple(sl)].shape) + (1j * rng.standard_normal(dc[tuple(sl)].shape) if np.iscomplexobj(dc) else 0)
        try:
            dv = _pk(dc)
            test(f"harmonic slot {k}", dv)
        except Exception as e:
            print(f"harmonic slot {k}: skip ({e})")
# v90 enrichment (ENRICH_SPEC sec.5 item 8): perturb ONLY enrichment columns of harmonic k = 0, 1, K
_C = gc._core_for(S); _b = _C.basis
if int(getattr(_b, "n_enr", 0) or 0) > 0:
    import gal_fourier as gf
    sl, K_ = _b.enr_slice, _C.K
    for k in sorted({0, 1, K_}):
        dc = np.zeros((2 * K_ + 1, 2 * _C.M + 1, _C.n), complex)
        dc[K_ + k][:, sl] = rng.standard_normal((2 * _C.M + 1, _b.n_enr)) + 1j * rng.standard_normal((2 * _C.M + 1, _b.n_enr))
        test(f"enr slots k={k}", _pk(gf.P_S(gf.make_real(dc))))
# v93 zone: k = 0, 1, K restricted to the band crossing M_in (M_in-1 <= |m| <= M_in+1); act-masked by pack
if _Z is not None:
    import gal_fourier as gf
    K_, M_ = _C.K, _C.M; Mi = int(_Z.M_in) if hasattr(_Z, "M_in") else int(np.asarray(_Z.act).all(axis=1).sum() // 2)
    mvz = gf.mvec(M_); band = (np.abs(mvz) >= Mi - 1) & (np.abs(mvz) <= Mi + 1)
    print(f"zone: M_in {Mi} M_out {M_} n_out {_Z.n_out} x_len {x.size}", flush=True)
    for k in sorted({0, 1, K_}):
        dc = np.zeros((2 * K_ + 1, 2 * M_ + 1, _C.n), complex)
        sh = dc[K_ + k][band].shape
        dc[K_ + k][band] = (rng.standard_normal(sh) + 1j * rng.standard_normal(sh)) * np.asarray(_Z.act)[band]
        test(f"zone band k={k}", _pk(gf.P_S(gf.make_real(dc))))

#!/usr/bin/env python3
"""defect_run.py -- certified Galerkin defect of a checkpoint (147_DEFECT_SIDE.md; B12).

    python3 defect_run.py CHECKPOINT.npz [OUT.json] [--gal DIR] [--mchunk 4] [--cells 1048576]

Evaluates F_G(xbar) = gal_core residual (all rows: Galerkin, closure rows A/B, no phase row) in double-double with
  * the arb-enclosed Oseen wake source s_m (dd_tables.ssrc_arb), not gal_bc's float scipy ssrc;
  * the error-free Ozaki contraction path (memory O(slices x (rows + cols) x n)) and q-chunked dd FFT products;
and the rigorous run-time bound |R_dd - R_exact| <= b (dd_bounds.runtime_bound).  Reports per row class the dd
residual, the float gal_core residual, the certified sup and l2 upper bounds  |R_dd| + b.
xbar is taken EXACTLY as stored (float coefficients, lo = 0; Omega float); meta dtn_anchor is frozen (load_xbar).
"""
import os, sys, time, json
import numpy as np

args = [a for a in sys.argv[1:]]
def opt(name, default):
    if name in args:
        i = args.index(name); v = args[i + 1]; del args[i:i + 2]; return v
    return default
GAL = opt("--gal", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gal"))
MCH = int(opt("--mchunk", "4"))
os.environ.setdefault("DD_CONV_CELLS", opt("--cells", str(1 << 20)))
sys.path.insert(0, GAL)
import defect_dd as DD, dd_bounds as DB, gal_core        # noqa: E402

ck = args[0]
out = args[1] if len(args) > 1 else os.path.splitext(ck)[0] + "_defect.json"
z = np.load(ck, allow_pickle=False)
meta = json.loads(str(z["meta"])) if "meta" in z.files else {}
s = meta.get("size_spec") or meta.get("size")
if isinstance(s, dict):
    s = s.get("spec") or ",".join(str(s[k]) for k in ("elems", "p", "M", "K"))
size = s
c, Om, meta = DD.load_xbar(ck, size)
core = gal_core._core_for(size)
K, M = core.K, core.M
print(f"[defect] {ck}: size {size} (n={core.n}, nq={len(core.rq)}), Omega {Om!r}, "
      f"anchor {meta.get('dtn_anchor')}", flush=True)
t = time.time(); Rf = core.residual(c, Om)
print(f"[defect] float gal_core residual: max {np.abs(Rf).max():.3e}, l2 {np.linalg.norm(Rf):.3e} ({time.time()-t:.0f}s)", flush=True)
Dd = DD.DDDefect(core, conv="fft", contract="ozaki")
print(f"[defect] row-B DtN mode {Dd.dtn}; ssrc {Dd.ssrc_mode}", flush=True)
cd = DD.CD(c.real, None, c.imag, None)
t = time.time(); R, _ = Dd.residual(cd, (Om, 0.0), mchunk=MCH)
print(f"[defect] dd residual {time.time()-t:.0f}s; ozaki ns_x {Dd.oz.ns_x} ns_y {Dd.oz.ns_y} terms {Dd.oz.nterms}", flush=True)
t = time.time(); b = DB.runtime_bound(Dd, cd, (Om, 0.0), mchunk=MCH)
print(f"[defect] run-time bound {time.time()-t:.0f}s", flush=True)
Rd = R.c128()
ti = core.basis.trace_idx
rA = np.zeros(Rd.shape, bool); rA[:, np.arange(2 * M + 1) != M, ti[0]] = True
rB = np.zeros(Rd.shape, bool); rB[:, :, ti[1]] = True
res = {"checkpoint": ck, "size": size, "Omega": Om, "dtn": Dd.dtn, "ssrc": Dd.ssrc_mode, "meta_res": meta.get("res"),
       "depth": {k: (list(v) if isinstance(v, tuple) else v) for k, v in b["depth"].items()}, "gammaL": b["gammaL"],
       "Tconv_max": float(b["Tconv"].max()), "Tflush_max": float(b["Tflush"].max()),
       "oz_unscale_abs": float(getattr(Dd.oz, "unscale_abs", 0.0)), "rows": {}}
for nm, msk in (("all", np.ones(Rd.shape, bool)), ("galerkin", ~(rA | rB)), ("rowA", rA), ("rowB", rB)):
    up = np.abs(Rd[msk]) + b["R"][msk] + 2.0 ** -570 * max(1, Dd.oz.nterms)   # v28: Ozaki exact; subnormal-unscale 2^-1070 per term times downstream gain G<=2^500 (m, m^2, nu, W, test fields)
    res["rows"][nm] = {"dd_max": float(np.abs(Rd[msk]).max()), "float_max": float(np.abs(Rf[msk]).max()),
                       "dd_minus_float_max": float(np.abs(Rd - Rf)[msk].max()), "bound_max": float(b["R"][msk].max()),
                       "TR_max": float(b["T"][msk].max()), "cert_sup_upper": float(up.max() * (1 + 1e-15)),
                       "cert_l2_upper": float(np.sqrt(np.sum(up ** 2)) * (1 + 1e-12)), "l2_dd": float(np.linalg.norm(Rd[msk]))}
    print(f"[defect] {nm:9s}: " + "  ".join(f"{k} {v:.3e}" for k, v in res["rows"][nm].items()), flush=True)
res["rowA_k0_arb_vs_float_ssrc_max"] = float(np.abs(Rd - Rf)[K][:, ti[0]].max())
print(f"[defect] row A (k=0): |dd(arb ssrc) - float(scipy ssrc)| max {res['rowA_k0_arb_vs_float_ssrc_max']:.3e}", flush=True)
json.dump(res, open(out, "w"), indent=1)
print(f"[defect] wrote {out}", flush=True)

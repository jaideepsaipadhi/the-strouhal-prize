"""326 (c): band-edge / transparency defects of a converged orbit on r = R, per harmonic k, in the Neumann-dual norm N.

Definitions (doc 326 sec. 3).  om_k, omr_k: the orbit's vorticity trace coefficients (|m| <= M) at R (k = 0 incl. base).
  delta_in,k  := R (omr_k - X_k om_k)                    in-band row-B transparency residual against the EXACT DtN
                 (X_0 from the arb k = 0 table; X_k, k != 0, from the arb k-tables if --ktab DIR has them, else the float
                 reference via the symbol-defect operator D_k of sym326: delta_in,k = rowB_decl,k - R D_k om_k)
  delta_tr,k  := R (I - P_M) X_k om_k                    band-edge (out-of-band) part: exterior om_r above M,
                 ||delta_tr,k||_2 <= S_k := R sum_m' c_k(m') |om_k,m'|   (c_k from sym326 / 313 oob)
An om_r jump g = delta/R on r = R with continuous (psi, psi_r, om) forces a pressure jump [p]_m = nu delta_m / (i m) (m != 0),
i.e. rho_edge = [p] n delta_R, and for phi in H^1(R^2) (|m| 2 pi |phi_m|^2 <= half the Dirichlet energy on each side):
  ||rho_edge||_N <= sqrt(pi) nu R (sum_{m != 0} |delta_m|^2 / m^2)^{1/2}  +  |F|,   |F| <= 2 pi nu R (|delta_1| + |delta_-1|)
  ||rho_tr||_N   <= sqrt(pi) nu R S_k / (M + 1)          (all |m| > M >= 2: no force part)
The m = 0 entry delta_0 (swirl, om_r jump without pressure) is reported separately.
K0 loop (k = 0):  L0 := c_S2 * N_A * (||rho_in,0||_N + ||rho_tr,0||_N + rest)  must be <= eps  (doc 326 sec. 4).
usage: GAL_R=300 GAL_RE=65 python3 edge326.py ORBIT.npz SIZE SYM326.npz [--k0tab=X0.npz] [--k0oob=OOB313.npz] [--ktab=DIR]
                                              [--NA=1.2e3] [--cS2=12] [--eps=0.05] [--json=out.json]"""
import sys, os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "gal")); sys.path.insert(0, HERE)
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict((a[2:].split("=") + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
ck, S, symf = args[:3]
os.environ.setdefault("GAL_DTN_K0", "off")
import gal_newton as gn, gal_core as gc, gal_bc as gb
gn.set_re(float(os.environ.get("GAL_RE", "65")))
x, meta = gn.load_checkpoint(ck)
C = gc._core_for(S)
c, Om = gc.unpack_x(x, S)
b, K, M = C.basis, C.K, C.M
Rr = float(b.nodes[-1])
nu = 2.0 / float(os.environ.get("GAL_RE", "65"))
sym = np.load(symf)
NA, cS2, eps = float(opts.get("NA", 1.2e3)), float(opts.get("cS2", 12.0)), float(opts.get("eps", 0.05))
if int(sym["M"]) != M or abs(float(sym["R"]) - Rr) > 1e-9:
    sys.exit("sym326 file is for M=%s R=%s, orbit has M=%d R=%g" % (sym["M"], sym["R"], M, Rr))
print("orbit %s size %s  Omega %.10f (sym326 at %.10f)  R %g  meta bc_m0=%s dtn_k0=%s dtn_knz=%s" % (
    ck, S, Om, float(sym["Omega"]), Rr, meta.get("bc_m0"), meta.get("dtn_k0"), meta.get("dtn_knz")), flush=True)
TR = gb.trace_coeffs(b, c, Rr)
mm = np.arange(-M, M + 1)
nz = mm != 0


def nnorm(delta):
    core = np.sqrt(np.pi) * nu * Rr * np.sqrt(np.sum(np.abs(delta[nz]) ** 2 / mm[nz] ** 2))
    F = 2 * np.pi * nu * Rr * (abs(delta[M + 1]) + abs(delta[M - 1]))
    return core, F


cl = gb.Closure(M, R=Rr, Re=float(os.environ.get("GAL_RE", "65")), wake_source=False, dtn="symbol")
out = []
for k in range(0, K + 1):
    T = TR[K + k].T.copy()
    if k == 0:
        T = T + gb._base_trace(Rr, M)
    om, omr = gb.omega_from_psi(T, Rr, M)
    a = np.abs(om)
    nom = np.linalg.norm(om)
    tq = (int(0.75 * M), int(0.875 * M), M - 8)
    tail = {t: float(np.linalg.norm(om[np.abs(mm) > t]) / max(nom, 1e-300)) for t in tq}
    src = None
    if k == 0 and opts.get("k0tab"):
        X = np.load(opts["k0tab"])["X"]; src = "arb X0 table"
        din = Rr * (omr - X @ om)
    elif k > 0 and opts.get("ktab"):
        import dtnk_326 as T326
        fn = os.path.join(opts["ktab"], T326.table_name(M, Rr, float(os.environ.get("GAL_RE", "65")), k, Om))
        cand = [f for f in os.listdir(opts["ktab"]) if f.startswith("dtnKarb_v1_M%d_R%r_Re%r_k%d_" % (M, Rr, 65.0, k))]
        if cand:
            d = np.load(os.path.join(opts["ktab"], cand[0]), allow_pickle=True)
            Os = json.loads(str(d["meta"]))["Omega"]
            Xk = d["X"] + (Om - Os) * d["dX"]
            din = Rr * (omr - Xk @ om); src = "arb X_k table (Omega* %.10f, Taylor %.1e)" % (Os, Om - Os)
    if src is None and ("D%d" % k) in sym.files:
        decl = cl.rows_from_omega(k, Om, om, omr)                  # production symbol row residual on the orbit
        din = decl - Rr * (sym["D%d" % k] @ om); src = "symbol row - R D_k om (float reference D_k)"
    cks = sym["c%d" % k] if ("c%d" % k) in sym.files else None
    if k == 0 and opts.get("k0oob"):
        cks = np.load(opts["k0oob"])["c"]
    Sk = Rr * float(cks @ a) if cks is not None else float("nan")
    Nin, F = nnorm(din) if src else (float("nan"), float("nan"))
    Ntr = np.sqrt(np.pi) * nu * Rr * Sk / (M + 1)
    r = dict(k=k, om_norm=float(nom), omr_norm=float(np.linalg.norm(omr)), tail_frac=tail, om_M=float(a[-1]),
             din_src=src, din_norm=float(np.linalg.norm(din)) if src else None, din_m0=float(abs(din[M])) if src else None,
             N_in=float(Nin), F_in=float(F), S_tr=Sk, N_tr=float(Ntr))
    out.append(r)
    print("k=%d |om| %.3e |om_r| %.3e tail>%d %.2e >%d %.2e >%d %.2e |om_M| %.2e | in-band |delta| %.3e (m=0 %.2e; %s)"
          " -> N %.3e + |F| %.3e | band-edge S %.3e -> N %.3e" % (k, nom, r["omr_norm"], tq[0], tail[tq[0]], tq[1], tail[tq[1]], tq[2], tail[tq[2]],
          a[-1], r["din_norm"] or float("nan"), r["din_m0"] or float("nan"), src, Nin, F, Sk, Ntr), flush=True)
r0 = out[0]
L0 = cS2 * NA * (r0["N_in"] + r0["F_in"] + r0["N_tr"])
print("K0 loop (edge part only, k=0): c_S2 %.3g * N_A %.3g * (%.3e + %.3e + %.3e) = %.3e  vs eps %.3g  -> %s" % (
    cS2, NA, r0["N_in"], r0["F_in"], r0["N_tr"], L0, eps, "PASS" if L0 <= eps else "FAIL"))
print("band-edge threshold (k=0): ||rho_tr,0||_N <= eps/(4 c_S2 N_A) = %.3e  -> %s ;  equivalently S_0 <= %.3e" % (
    eps / (4 * cS2 * NA), "PASS" if r0["N_tr"] <= eps / (4 * cS2 * NA) else "FAIL",
    eps / (4 * cS2 * NA) * (M + 1) / (np.sqrt(np.pi) * nu * Rr)))
if opts.get("json"):
    json.dump(dict(orbit=ck, size=S, Omega=Om, NA=NA, cS2=cS2, eps=eps, L0=L0, per_k=out), open(opts["json"], "w"), indent=1)

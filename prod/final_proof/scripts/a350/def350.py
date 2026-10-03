"""350: the three unmeasured pieces of ||rho_h,0||_N (doc 350_CORE_DEFECTS.md).

(a)+(b)  FULL interior k = 0 residual of the Galerkin orbit x_bar, in-space + out-of-space + interior band edge
         |m| in (M, 2M] (the part of the quadratic term gal_fourier.product truncates away).  Pressure is CHOSEN
         per mode m != 0 as p_m = i r F_th,m / m (tangential balance exact), so
            rho = F + grad p = (i r / m) (curl F)_m e_r   (smooth part, per element)
                + sum_nodes [p]_m n delta_{r_i},  [p]_m = -i nu r_i [zeta'_m] / m   (psi in C^2: only zeta' jumps)
         Bounds (350 sec.1, PROVED per mode m != 0, Fix(S) => no m = 0 at k = 0):
            Hardy per mode   ||phi_m / r|| <= ||grad phi_m|| / |m|
            one-sided trace  2 pi |m| |phi_m(r_i)|^2 <= ||grad phi||^2_{r > r_i}
         =>  ||rho_int||_N <= B_sm + B_nd,
            B_sm^2 = sum_{0<|m|<=2M} ||r^2 (curl F)_m||^2_{L2(D)} / m^4,
            B_nd   = sum_i sqrt(2 pi) r_i ( sum_m |[p]_m|^2 / |m| )^{1/2}.
         curl F (k = 0) = -nu Lap zeta_0 + [U . grad Z]_0, computed alias-free to |m| <= 2M; quadrature: two Gauss orders
         per element, difference reported (IND; arb owed).
(E)      exterior band edge sqrt(pi) nu R S_0/(M+1)  (326 Lemma, needs --oob), as rho347.
(c)      pressure on S2 = [a,b] for u = J0^-1 rho: Necas  ||p||_S2 <= beta^-1 ||grad p||_{H^-1(S2)},
            ||grad p||_{H^-1(S2)} <= ||rho||_N + nu ||grad u||_S2 + (U_inf + (b-a)/pi * G_inf) ||u||_S2
         beta = inf_m beta_m (annulus, per-mode Legendre discretisation, N-convergence printed; IND), U_inf, G_inf =
         sup |U_bar|, sup |grad U_bar| on S2 (k = 0 mean flow, sampled; IND).  Re-booked composite gain:
            G_S2' <= a1' N_grad + a0' N_0 + g P*/beta,   a1' = nu g P* (1 + 1/beta),  a0' = (U + nu/P*) g P* + g P* (U_inf + (b-a) G_inf/pi)/beta
         (N_grad, N_0 from na347 --s2; defaults = coarse r300 values of 347).
Also: spectral tail diagnostics (||zeta_0,m||_L2 decay in m, bubble energy decay in degree n per element) and the
in-band consistency check (projection of curl F residual vs core.residual rows not needed: --check does FD curl of core.momentum).
usage: python3 def350.py ORBIT.npz [--oob=F] [--Ngrad=221] [--N0=3920] [--U=1.2] [--s2=20,30] [--inspace=2e-8] [--json=F] [--check] [--edge]
  --edge: also write per_element M_e/B_edge for a single-zone orbit (always written when the zone is on)
"""
import sys, os, json, time
import numpy as np
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict((a[2:].split("=") + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
z = np.load(args[0], allow_pickle=True); meta = json.loads(str(z['meta'])); x = z['x']
os.environ['GAL_R'] = repr(float(meta.get('R', 100.0))); os.environ['GAL_RE'] = repr(float(meta.get('Re', 65.0)))
for key, env in (('bc_m0', 'GAL_BC_M0'), ('dtn_k0', 'GAL_DTN_K0'), ('dtn_knz', 'GAL_DTN_KNZ')):
    if meta.get(key) is not None:
        if os.environ.get(env) not in (None, '', str(meta[key])):
            sys.exit("def350: env %s=%s but checkpoint meta %s=%s -- refusing" % (env, os.environ[env], key, meta[key]))
        os.environ[env] = str(meta[key])
if (os.environ.get('GAL_GRADE') or None) != (meta.get('gal_grade') or None):   # v86: layout comes from meta spec (G token)
    sys.exit("def350: env GAL_GRADE=%r but checkpoint meta gal_grade=%r -- refusing" % (os.environ.get('GAL_GRADE'), meta.get('gal_grade')))
if meta.get('dtn_knz') == 'arb':
    os.environ['GAL_DTN_KNZ_OMEGA'] = meta['dtn_knz_omega_hex']
if meta.get('dtn_anchor') is not None: os.environ['GAL_DTN_ANCHOR'] = repr(float(meta['dtn_anchor']))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gal')); sys.path.insert(0, os.path.join(HERE, '..'))
import gal_core as gc, gal_bc as gb, gal_fourier as gf
_mtok = meta.get('gal_enrich') or None                     # v90 (ENRICH_SPEC P9): enrich token comes from checkpoint meta
if _mtok is not None and not os.environ.get('GAL_ENRICH', '').strip() and hasattr(gc, 'enrich_args'):
    if hasattr(gc, 'enrich_env') and _mtok[:1] == 'X':      # v91: exact round trip incl. bubble cap
        os.environ['GAL_ENRICH'] = gc.enrich_env(_mtok)
    else:
        _r, _kd, _w = gc.enrich_args(_mtok)                 # env unset -> adopt the meta token (legacy W kept readable)
        os.environ['GAL_ENRICH'] = ",".join([repr(_r), repr(_kd[1])] + ["%d:%r" % (k, v) for k, v in sorted(_kd.items()) if k >= 2]
                                            + ["w=%r" % _w])
if (gc._env_enrich() or None) != _mtok:   # layout from the meta spec; env must agree
    sys.exit("def350: env GAL_ENRICH=%r but checkpoint meta gal_enrich=%r -- refusing" % (gc._env_enrich(), _mtok))
t0 = time.time()
size = meta['size']['spec'] if isinstance(meta.get('size'), dict) else meta['size']
core = gc._core_for(size); c, Om = gc.unpack_x(x, size)
b, M, n, K = core.basis, core.M, core.n, core.K
R = float(b.nodes[-1]); nu = 2.0 / float(meta.get('Re', 65.0)); U = float(opts.get('U', 1.2))
mm = np.arange(-M, M + 1); m2 = np.arange(-2 * M, 2 * M + 1)
print(f"[def350] {args[0]} size {size} R={R:g} Om={Om:.10f} nu={nu:.5f} meta res {meta.get('res')}", flush=True)
out = dict(orbit=args[0], size=size, Om=Om, M=M, K=K, R=R)


def zone_info(core, size, elems, M):
    """v93 (ZONE_SPEC P9): (r_d, M_in, M_e per element) or None.  core.zone (P1 ZoneLayout) wins; else the Z token of the size."""
    z = getattr(core, 'zone', None)
    if z is not None:
        return float(z.r_d), int(z.M_in), np.asarray(z.elem_M, int)
    for t in str(size).split(','):
        t = t.strip()
        if t[:1] == 'Z' and t != 'Z0':
            r_d, M_in = float(t[1:].split(':')[0]), int(t[1:].split(':')[1])
            el = np.asarray(elems, float)
            return r_d, M_in, np.where(el[:, 1] <= r_d + 1e-9, M_in, M).astype(int)
    return None


ZI = zone_info(core, size, b.elems, M)


def psi_derivs(r):
    """psi coefficients and r-derivatives 0..4 at radii r, all (k, m), base added at k = 0, m = +-1."""
    if getattr(b, 'n_enr', 0):    # v90: harmonic-dependent enrichment columns -> eval(r, d, k) per k
        ps = [np.stack([c[K + k] @ b.eval(r, d, k).T for k in range(-K, K + 1)]) for d in range(5)]
    else:
        ps = [np.tensordot(c, b.eval(r, d), axes=([2], [1])) for d in range(5)]
    for d in range(5):
        g = gb.psi_base_radial(r, d)
        ps[d][K, M + 1] += g / 2j; ps[d][K, M - 1] += -g / 2j
    return ps


def fields(r):
    p0, p1, p2, p3, p4 = psi_derivs(r)
    m = mm[None, :, None].astype(float); ri = (1 / r)[None, None, :]
    ur = 1j * m * p0 * ri; ut = -p1
    zz = -(p2 + p1 * ri - m ** 2 * p0 * ri ** 2)
    z1 = -(p3 + p2 * ri - p1 * ri ** 2 - m ** 2 * p1 * ri ** 2 + 2 * m ** 2 * p0 * ri ** 3)
    z2 = -(p4 + p3 * ri - 2 * p2 * ri ** 2 + 2 * p1 * ri ** 3 - m ** 2 * p2 * ri ** 2 + 4 * m ** 2 * p1 * ri ** 3
           - 6 * m ** 2 * p0 * ri ** 4)
    return ur, ut, zz, z1, z2


def curlF0(r):
    """(4M+1, nr): k = 0 vorticity-equation residual  -nu Lap zeta + U.grad Z, exact (alias-free) to |m| <= 2M."""
    ur, ut, zz, z1, z2 = fields(r)
    m = mm[None, :, None].astype(float); ri = (1 / r)[None, None, :]
    adv = gf.product(ur, z1, 0, 2 * M) + gf.product(ut * ri, 1j * m * zz, 0, 2 * M)
    lap = (z2 + z1 * ri - m ** 2 * zz * ri ** 2)[K]
    cf = adv[0].copy(); cf[M:3 * M + 1] += -nu * lap
    return cf


def hardy(npe):
    r, w = b.quad(npe)
    cf = np.zeros((4 * M + 1, len(r)), complex); ch = 64
    for s in range(0, len(r), ch):
        cf[:, s:s + ch] = curlF0(r[s:s + ch])
    e2 = (2 * np.pi * (abs(cf) ** 2) * (w * r ** 5)[None]).sum(1)        # ||r^2 curlF_m||^2
    nz = m2 != 0
    per = np.zeros_like(e2); per[nz] = e2[nz] / m2[nz] ** 4.0
    plain = (2 * np.pi * (abs(cf) ** 2) * (w * r)[None]).sum(1)
    el = np.asarray(b.elems, float); ie = np.clip(np.searchsorted(el[:, 1], r), 0, len(el) - 1)
    pe = np.zeros((len(el), len(m2)))                                   # v85: per element x m (Hardy-weighted)
    for e in range(len(el)):
        s_ = ie == e
        pe[e] = (2 * np.pi * (abs(cf[:, s_]) ** 2) * (w * r ** 5)[s_][None]).sum(1)
    pe[:, nz] /= m2[nz] ** 4.0; pe[:, ~nz] = 0
    hardy.pe = pe
    return per, e2, plain


# ------------------------------------------------------------------ (a)+(b)
n1 = int(opts.get('q1', 2 * b.deg + 8)); n2 = n1 + 12
per1, e2a, pl1 = hardy(n1); per2, _, pl2 = hardy(n2)
inb = np.abs(m2) <= M
B_in, B_edge = np.sqrt(per2[inb].sum()), np.sqrt(per2[~inb].sum())
B_sm = np.sqrt(per2.sum()); qerr = abs(np.sqrt(per1.sum()) - B_sm)
print(f"(b) smooth interior (Hardy, |m|<=2M): B_sm = {B_sm:.3e}  [in-band |m|<=M {B_in:.3e} | interior band edge M<|m|<=2M {B_edge:.3e}]"
      f"  quad orders {n1}/{n2}: diff {qerr:.1e}   (m=0 entry |curlF_0|_L2 {np.sqrt(pl2[2*M]):.1e}, outside Fix(S))", flush=True)
shell = [(1, 8), (9, M // 2), (M // 2 + 1, (3 * M) // 4), ((3 * M) // 4 + 1, M), (M + 1, M + 4), (M + 5, 2 * M)]
sh = {f"{lo}-{hi}": float(np.sqrt(per2[(np.abs(m2) >= lo) & (np.abs(m2) <= hi)].sum())) for lo, hi in shell}
print("    by |m| shell: " + ", ".join(f"{k} {v:.2e}" for k, v in sh.items()))
# node layers
nodes = np.asarray(b.nodes, float)[1:-1]
jz = np.zeros((2 * M + 1, len(nodes)), complex)
for d_, sgn in ((1, -1), (1, +1)):
    pass
eps = 1e-11
zl = fields(nodes * (1 - eps))[3][K]; zr = fields(nodes * (1 + eps))[3][K]
jz = zr - zl
nzm = mm != 0
pj = np.zeros_like(jz); pj[nzm] = nu * nodes[None] * jz[nzm] / np.abs(mm[nzm])[:, None]
cost = np.sqrt(2 * np.pi) * nodes * np.sqrt((abs(pj[nzm]) ** 2 / np.abs(mm[nzm])[:, None]).sum(0))
B_nd = float(cost.sum())
print(f"(b) node layers [zeta'] at {len(nodes)} interior nodes: B_nd = {B_nd:.3e}  (max node r={nodes[np.argmax(cost)]:.3g}: {cost.max():.2e};"
      f" max |[zeta']| {abs(jz).max():.1e})")
B_int = B_sm + B_nd
# v85: per-element breakdown (B_sm^2 additive over elements; node layer attributed to the node at element's left end)
PE = hardy.pe; El = np.asarray(b.elems, float); _bi = b.bubble_idx
_rt = {}
for e in range(len(El)):
    ns = sorted(nn for ee, nn in _bi if ee == e)
    if len(ns) >= 4:
        en = np.array([np.sqrt((abs(c[:, :, _bi[(e, nn)]]) ** 2).sum()) for nn in ns]); h_ = len(ns) // 2
        _rt[e] = (-np.polyfit(ns[h_:], np.log(np.maximum(en[h_:], 1e-300)), 1)[0], en[-1] / max(en.max(), 1e-300))
print("    per element: e [r_a,r_b]  B_sm,e (sqrt) share%  | node@r_b B_nd,i | bubble rate/deg last/max")
pel = []
for e in range(len(El)):
    be = float(np.sqrt(PE[e].sum())); nd = float(cost[e]) if e < len(cost) else 0.0
    rt = _rt.get(e, (float('nan'), float('nan')))
    print(f"    {e:3d} [{El[e,0]:8.3f},{El[e,1]:8.3f}]  {be:.3e} {100*PE[e].sum()/max(per2.sum(),1e-300):5.1f}%  | {nd:.2e} | {rt[0]:7.3f} {rt[1]:.1e}")
    pel.append(dict(e=e, ra=El[e,0], rb=El[e,1], B_sm=be, B_nd_right=nd, rate=float(rt[0]), lastmax=float(rt[1])))
mabs = np.abs(m2); hdr = list(range(1, 9))
print("    per element x |m| (sqrt Hardy contrib), |m|=" + " ".join(f"{k:8d}" for k in hdr) + "   9..M  M+1..2M")
for e in range(len(El)):
    row = [np.sqrt(PE[e][mabs == k].sum()) for k in hdr] + [np.sqrt(PE[e][(mabs >= 9) & (mabs <= M)].sum()), np.sqrt(PE[e][mabs > M].sum())]
    print(f"    {e:3d} " + " ".join(f"{v:8.1e}" for v in row))
    pel[e]['m_shell'] = [float(v) for v in row]
out['per_element'] = pel
# Fix B (ZONE_SPEC sec.11 #8 v2): per-element band M_e and interior band-edge norm M_e<|m|<=2M_e (M_e = M single zone)
# v94: emitted when the zone is on, or on request (--edge) for single-zone runs; zone-off default json stays byte-identical to v93
_Me = ZI[2] if ZI is not None else [M] * len(El)
for e in (range(len(El)) if (ZI is not None or 'edge' in opts) else ()):
    pel[e]['M_e'] = int(_Me[e]); pel[e]['B_edge'] = float(np.sqrt(PE[e][(mabs > _Me[e]) & (mabs <= 2 * _Me[e])].sum()))
if getattr(b, 'n_enr', 0):        # v90: wave share per enriched element, enrich_idx[(e, n)]
    print(f"    enrichment {getattr(b, 'enrich', None)}: per element |c_wave| / |c_bubble| (k != 0, all m)")
    kz = np.arange(2 * K + 1) != K
    for e in sorted({ee for ee, _ in b.enrich_idx}):
        jw = [j for (ee, _), j in b.enrich_idx.items() if ee == e]; jb = [j for (ee, nn), j in b.bubble_idx.items() if ee == e]
        aw, ab = np.sqrt((abs(c[kz][:, :, jw]) ** 2).sum()), np.sqrt((abs(c[kz][:, :, jb]) ** 2).sum())
        print(f"    {e:3d} [{El[e,0]:8.3f},{El[e,1]:8.3f}] wave {aw:.3e} bubble {ab:.3e}")
        pel[e]['c_wave'] = float(aw); pel[e]['c_bubble'] = float(ab)
elif getattr(b, 'enrich', None):  # v89 legacy (W token, frozen)
    print(f"    enrichment {b.enrich}: per element |c_wave| / |c_bubble| (all k,m)")
    for e in sorted({ee for ee, *_ in b.enrich_idx}):
        jw = [j for (ee, *_), j in b.enrich_idx.items() if ee == e]; jb = [j for (ee, nn), j in b.bubble_idx.items() if ee == e]
        aw, ab = np.sqrt((abs(c[:, :, jw]) ** 2).sum()), np.sqrt((abs(c[:, :, jb]) ** 2).sum())
        print(f"    {e:3d} [{El[e,0]:8.3f},{El[e,1]:8.3f}] wave {aw:.3e} bubble {ab:.3e}")
        pel[e]['c_wave'] = float(aw); pel[e]['c_bubble'] = float(ab)
out.update(B_sm=B_sm, B_in=B_in, B_edge_int=B_edge, B_quad_diff=qerr, B_nd=B_nd, B_int=B_int, shells=sh)
if ZI is not None:   # v93 ZONE_SPEC sec.8: per-element band M_e; edge M_e<|m|<=2M_e; zgap; zclamp
    r_d, M_in, Me = ZI
    inn = Me == M_in
    pin = sum(PE[e][mabs <= Me[e]].sum() for e in range(len(El)))
    pedge = [PE[e][(mabs > Me[e]) & (mabs <= 2 * Me[e])].sum() for e in range(len(El))]
    pbey = sum(PE[e][mabs > 2 * Me[e]].sum() for e in range(len(El)))     # must be 0 up to rounding (alias-free per zone)
    zgap = float(np.sqrt(sum(PE[e][(mabs > M_in) & (mabs <= M)].sum() for e in range(len(El)) if inn[e])))
    Bi_z, Be_z = float(np.sqrt(pin)), float(np.sqrt(sum(pedge)))
    Be_in, Be_out = float(np.sqrt(sum(p for p, f in zip(pedge, inn) if f))), float(np.sqrt(sum(p for p, f in zip(pedge, inn) if not f)))
    # zclamp: sec.2 cut estimate -- content of modes |m|>M_in on the first outer element [r_d, r_d+h1], H^3-weighted
    eo = [e for e in range(len(El)) if not inn[e]]; e1 = min(eo, key=lambda e: El[e, 0]) if eo else None
    zcl = zrel = float('nan')
    if e1 is not None:
        h1 = El[e1, 1] - El[e1, 0]; rq, wq = b.quad(n2); sel = (rq >= El[e1, 0]) & (rq <= El[e1, 1]); rq, wq = rq[sel], wq[sel]
        ps = psi_derivs(rq); hi = np.abs(mm) > M_in
        num = sum((abs(ps[d][:, hi]) ** 2 * (wq * rq)[None, None]).sum() * (1.0 / h1) ** (2 * (3 - d)) for d in range(4))
        den = sum((abs(ps[d]) ** 2 * (wq * rq)[None, None]).sum() * (1.0 / h1) ** (2 * (3 - d)) for d in range(4))
        zcl, zrel = float(np.sqrt(2 * np.pi * num)), float(np.sqrt(num / max(den, 1e-300)))
    print(f"(zone) r_d={r_d:g} M_in={M_in} M_out={M}: in-band (|m|<=M_e) {Bi_z:.3e} | interior band edge M_e<|m|<=2M_e {Be_z:.3e}"
          f" [inner {Be_in:.3e} | outer {Be_out:.3e}] | beyond 2M_e {np.sqrt(pbey):.1e}")
    print(f"(zone) zgap (inner elements, M_in<|m|<=M_out) {zgap:.3e};  zclamp (H^3, |m|>M_in on first outer element) {zcl:.3e} rel {zrel:.2e}")
    B_in, B_edge = Bi_z, Be_z
    out.update(B_in=B_in, B_edge_int=B_edge, B_edge_int_inner=Be_in, B_edge_int_outer=Be_out, zgap=zgap, zclamp=zcl, zclamp_rel=zrel,
               zone=dict(r_d=r_d, M_in=M_in, M_out=M, elem_M=[int(v) for v in Me],
                         **{'in': dict(B_in=float(np.sqrt(sum(PE[e][mabs <= Me[e]].sum() for e in range(len(El)) if inn[e]))), B_edge=Be_in),
                            'out': dict(B_in=float(np.sqrt(sum(PE[e][mabs <= Me[e]].sum() for e in range(len(El)) if not inn[e]))), B_edge=Be_out)}))

# ------------------------------------------------------------------ --check: curl F vs FD curl of core.momentum (in-band)
if opts.get('check'):
    rr = np.array([0.5 * (b.elems[len(b.elems) // 2][0] + b.elems[len(b.elems) // 2][1])]); h = 1e-4 * rr
    def Fk0(r):
        Fr, Ft = core.momentum(c, Om, r); return Fr[K, :, 0], Ft[K, :, 0]
    Frp, Ftp = Fk0(rr + h); Frm, Ftm = Fk0(rr - h); Fr0, Ft0 = Fk0(rr)
    fd = ((rr + h) * Ftp - (rr - h) * Ftm) / (2 * h) / rr - 1j * mm * Fr0 / rr
    ex = curlF0(rr)[M:3 * M + 1, 0]
    print(f"[check] r={rr[0]:.3g}: |curlF - FD curl(core.momentum)| = {np.linalg.norm(ex - fd):.2e}  (|curlF| {np.linalg.norm(ex):.2e}; FD O(h^2))")

# ------------------------------------------------------------------ (E) exterior band edge (as rho347)
NE = float('nan')
T = gb.trace_coeffs(b, c, R)[K].T.copy() + gb._base_trace(R, M); om, omr = gb.omega_from_psi(T, R, M)
if opts.get('oob'):
    d = np.load(opts['oob']); cc = d['c'] if 'c' in d.files else d['c0']
    if len(cc) == len(om):
        NE = float(np.sqrt(np.pi) * nu * R * R * float(cc @ abs(om)) / (M + 1))
    else:
        print(f"(E) oob table length {len(cc)} != 2M+1 = {len(om)}: skipped")
print(f"(E) exterior band edge -> N {NE:.3e}")
out['N_E'] = NE

# ------------------------------------------------------------------ tails
r, w = b.quad(n2)
zm = np.zeros(2 * M + 1)
for s in range(0, len(r), 64):
    zz = fields(r[s:s + 64])[2][K]
    zm += (2 * np.pi * abs(zz) ** 2 * (w * r)[s:s + 64][None]).sum(1)
zm = np.sqrt(zm)
pos = np.arange(M // 2, M + 1); y = np.log(np.maximum(zm[M + pos], 1e-300))
sig_m = -np.polyfit(pos, y, 1)[0]
print(f"tail m: ||zeta_0,m||_L2 at m=1 {zm[M+1]:.2e}, M/2 {zm[M+M//2]:.2e}, 3M/4 {zm[M+3*M//4]:.2e}, M {zm[2*M]:.2e};"
      f" fitted rate sigma_m = {sig_m:.4f}/mode (m in [M/2,M]); |om_0(R)| at M {abs(om[-1]):.2e}")
bi = b.bubble_idx; E_ = 1 + max(e for e, _ in bi); rates = []
for e in range(E_):
    ns = sorted(nn for ee, nn in bi if ee == e)
    if len(ns) < 4: continue
    en = np.array([np.sqrt((abs(c[:, :, bi[(e, nn)]]) ** 2).sum()) for nn in ns])
    h_ = len(ns) // 2
    sl = -np.polyfit(ns[h_:], np.log(np.maximum(en[h_:], 1e-300)), 1)[0]
    rates.append((e, b.elems[e], sl, en[-1] / max(en.max(), 1e-300)))
worst = min(rates, key=lambda t: t[2]) if rates else None
if worst:
    print(f"tail p: bubble-energy decay per degree, worst element {worst[0]} [{worst[1][0]:.3g},{worst[1][1]:.3g}] rate {worst[2]:.3f}, last/max {worst[3]:.1e};"
          f" median rate {np.median([t[2] for t in rates]):.3f}")
out.update(sigma_m=float(sig_m), zeta_m_M=float(zm[2 * M]), p_rates=[(int(e), float(s_), float(q)) for e, _, s_, q in rates])

# ------------------------------------------------------------------ (c) pressure on S2
a_, b_ = [float(v) for v in opts.get('s2', '20,30').split(',')]


def beta_m(m, N):
    x_, wx = np.polynomial.legendre.leggauss(N + 12)
    rq = (a_ + b_) / 2 + (b_ - a_) / 2 * x_; jac = (b_ - a_) / 2; W = wx * jac * rq
    L = np.polynomial.legendre
    Pn = np.array([L.legval(x_, np.eye(N)[i]) for i in range(N)])
    dPn = np.array([L.legval(x_, L.legder(np.eye(N)[i])) for i in range(N)]) / jac
    bub = 1 - x_ ** 2; dbub = -2 * x_ / jac
    phi = bub[None] * Pn; dphi = dbub[None] * Pn + bub[None] * dPn               # N velocity shapes (H^1_0)
    Z = np.zeros_like(phi)
    # v = (vr, vt) stacked: first N vr, next N vt
    Vr = np.vstack([phi, Z]); Vt = np.vstack([Z, phi]); dVr = np.vstack([dphi, Z]); dVt = np.vstack([Z, dphi])
    g = [dVr, dVt, (1j * m * Vr - Vt) / rq, (1j * m * Vt + Vr) / rq]
    A = sum((f.conj() * W) @ f.T for f in g)
    q = Pn[:N - 1]; Mq = (q * W) @ q.T
    div = dVr + Vr / rq + 1j * m * Vt / rq
    B = (q * W) @ div.T                                                          # (Nq, 2N)
    S = B @ np.linalg.solve(A, B.conj().T); S = (S + S.conj().T) / 2
    import scipy.linalg as la
    return float(np.sqrt(max(la.eigvalsh(S, Mq)[0], 0)))


mlist = sorted(set([1, 2, 3, 5, 8, 12, 20, 30, 50, 80, 128, 200, 300]))
bt = {N: [beta_m(m, N) for m in mlist] for N in (24, 40)}
beta = min(bt[40]); im_ = int(np.argmin(bt[40]))
print(f"(c) Necas/LBB on S2=[{a_:g},{b_:g}] per mode (N=24 | N=40): " +
      ", ".join(f"m={m} {bt[24][i]:.4f}|{bt[40][i]:.4f}" for i, m in enumerate(mlist)))
# mean-flow sup on S2
rs = np.linspace(a_, b_, 41); th = 2 * np.pi * np.arange(4 * M + 4) / (4 * M + 4)
ur, ut, zz, z1, z2 = fields(rs)
p0, p1, p2, p3, p4 = psi_derivs(rs)
mf = mm[:, None].astype(float)
def phys(co): return np.real(np.exp(1j * th[:, None, None] * mm[None, :, None]) * co[None]).sum(1)
Ur_, Ut_ = phys(ur[K]), phys(ut[K])
dur = 1j * mf * (p1[K] / rs - p0[K] / rs ** 2); dut = -p2[K]
g1 = (1j * mf * ur[K] - ut[K]) / rs; g2 = (1j * mf * ut[K] + ur[K]) / rs
Gs = np.sqrt(sum(phys(f) ** 2 for f in (dur, dut, g1, g2)))
Uinf, Ginf = float(np.sqrt(Ur_ ** 2 + Ut_ ** 2).max()), float(Gs.max())
Pst = 28.11054232 if (a_, b_) == (20.0, 30.0) else float(opts.get('Pstar', 'nan'))
gg = 1.0 / (b_ - a_)
Ngrad, N0 = float(opts.get('Ngrad', 221.0)), float(opts.get('N0', 3920.0))
a1o, a0o = (nu + 1) * gg * Pst, (U + nu / Pst) * gg * Pst
a1n = nu * gg * Pst * (1 + 1 / beta)
a0n = (U + nu / Pst) * gg * Pst + gg * Pst * (Uinf + (b_ - a_) * Ginf / np.pi) / beta
Gold, Gnew = a1o * Ngrad + a0o * N0, a1n * Ngrad + a0n * N0 + gg * Pst / beta
print(f"(c) beta = min_m beta_m = {beta:.4f} (m={mlist[im_]});  sup_S2|U_bar| {Uinf:.3f}, sup_S2|grad U_bar| {Ginf:.3e}")
print(f"(c) triangle-form gain: convention (p<=|grad u|) a1 {a1o:.3f} a0 {a0o:.3f} -> {Gold:.3e};   Necas-booked a1' {a1n:.3f} a0' {a0n:.3f}"
      f" +gP*/beta {gg*Pst/beta:.2f} -> {Gnew:.3e}  (ratio {Gnew/Gold:.2f}; N_grad {Ngrad:g}, N_0 {N0:g})")
out.update(beta=beta, beta_table={str(N): dict(zip(map(str, mlist), v)) for N, v in bt.items()}, U_inf=Uinf, G_inf=Ginf,
           G_conv=Gold, G_necas=Gnew, ratio=Gnew / Gold)

# ------------------------------------------------------------------ verdict
ins = float(opts.get('inspace', 2e-8))
tot = ins + B_int + (0 if np.isnan(NE) else NE)
for lab, G in (("G_S2 347 (1.88e4)", 1.88e4), ("G_S2 x Necas ratio", 1.88e4 * Gnew / Gold)):
    print(f"VERDICT [{lab}]: (in-space {ins:.1e} + B_int {B_int:.3e} + E {NE:.3e}) = {tot:.3e};  target {0.05/G:.2e} -> "
          f"{'PASS' if tot * G <= 0.05 else 'FAIL'}  (loop {tot*G:.2e} vs 0.05)")
out.update(total=tot, target_347=0.05 / 1.88e4, target_necas=0.05 / (1.88e4 * Gnew / Gold))
print(f"[{time.time()-t0:.1f}s]")
if opts.get('json'):
    json.dump(out, open(opts['json'], 'w'), indent=1, default=float)

"""b8_orbit.py -- 90 Sec.3c (v22 B8): Theorem B(-rad) on a REAL converged Galerkin orbit x (gal_newton checkpoint).
  python3 b8_orbit.py X.npz [--size E,p,M,K] [--prolong E,p,M,K] [--dtn symbol|exact] [--ks 0,1] [--workers N] [--no-svd]
Blocks are restricted to the real Fix(S) subspace the NK map lives on (gal_fourier.pack/unpack, parity -1):
  k = 0 : c[0,m] = i y_m, c[0,-m] = -i y_m (m = 1..M)            -> real L0 (M nj), drag border b = 1 (real D)
  k = 1 : c[1,m] = c[1,-m] = z_m (m = 0..M, complex)              -> complex (M+1) nj, realified, phase border b = 1
Reports: ||L^-1||_inf, ||L^-T||_inf (Theorem 1), s_D / gamma arb-enclosed (Theorem B-rad, radii 4u|.|), the bordered
||M^-1||_inf and ||M^-T||_inf, and the rigorous  sigma_min >= 1/sqrt(||.^-1||_1 ||.^-1||_inf)  (Euclidean, packed
coordinates) for both L and the bordered M; float SVD values for comparison (unless --no-svd)."""
import sys, os, json, time, argparse
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, 'gal'))
import numpy as np, scipy.sparse as sp
ap = argparse.ArgumentParser(); ap.add_argument('x'); ap.add_argument('--size'); ap.add_argument('--prolong')
ap.add_argument('--dtn', default=None); ap.add_argument('--ks', default='0,1'); ap.add_argument('--workers', type=int, default=1)
ap.add_argument('--no-svd', dest='svd', action='store_false'); ap.add_argument('--out')
ap.add_argument('--parts', default='elem', choices=['elem', 'one'])
ap.add_argument('--bm', default=None)   # int | 'auto' (smallest bm with dropped mass <= --bm-rho)   # m-coupling truncation (None = full); dropped mass -> Lemma N (146 Sec.2.3)
ap.add_argument('--bm-rho', dest='bm_rho', type=float, default=1e-9)
ap.add_argument('--mem-cap', dest='mem_cap', type=float, default=15.0)   # GB: refuse (exit 5) if the dense-block model exceeds it
ap.add_argument('--profile-only', dest='profile_only', action='store_true')
ap.add_argument('--cache', default=None)   # dir: packed blocks + border saved after assembly, reused on rerun (same x, size, dtn, bm)
ap.add_argument('--store', default=None)   # certinv2 --store (memmap Q~, rhoW)
a = ap.parse_args()
if a.dtn: os.environ['GAL_DTN'] = a.dtn              # before any gal_bc row is built (resolve_dtn freezes per M)
import certinv2 as C
import gal_core as gc, gal_jac as J, gal_bc as bc, gal_fourier as gf
z = np.load(a.x, allow_pickle=True); meta = json.loads(str(z['meta'])) if 'meta' in z.files else {}
size = a.size or (meta.get('size_spec') if isinstance(meta.get('size_spec'), str) and ',Z' in meta.get('size_spec', '') else None) \
    or ','.join(str(meta['size'][k]) for k in ('elems', 'p', 'M', 'K'))    # P10: a zone x carries its Z token in size_spec
Re = float(meta.get('Re', 65.0)); gc.set_re(Re)
if meta.get('dtn_anchor') is not None: bc.set_dtn_anchor(meta['dtn_anchor'])
x = np.asarray(z['x'], float); xref = np.asarray(z['xref'], float) if 'xref' in z.files else x
if a.prolong:
    import gal_newton as gn
    x = gn.prolong_gal(x, size, a.prolong); xref = gn.prolong_gal(xref, size, a.prolong); size = a.prolong
bc.check_meta_convention(meta, 'b8_orbit')                  # v69 (326): refuse a convention mismatch
core = gc._core_for(size); c, Om = gc.unpack_x(x, size); cref, _ = gc.unpack_x(xref, size)
gc.set_phase_ref(size, cref)
K, M, nj = core.K, core.M, core.n; nm = 2*M + 1
mode = bc.resolve_dtn(M)
if mode == 'exact' and meta.get('dtn_anchor') is None: bc.set_dtn_anchor(bc.dtn_anchor(Om))
print(json.dumps(dict(x=a.x, size=size, Re=Re, Omega=Om, dtn=mode, anchor=bc.get_dtn_anchor(), nj=nj,
                      resid=float(np.linalg.norm(gc.residual(x, size))))), flush=True)
kw = dict(near=0, workers=a.workers, store=a.store)
if a.store: os.makedirs(a.store, exist_ok=True)


ZONE = getattr(core, 'zone', None)    # ZONE_SPEC §8 (P10): restrict packed blocks to act (zone Jacobian = restriction)


def zone_keep(k):
    """packed positions kept in zone mode: k=0 rows (|m|-1)*nj+j, m=1..M; k=1 rows m*nj+j, m=0..M."""
    ms = range(1, M + 1) if k == 0 else range(0, M + 1)
    return np.concatenate([i*nj + np.nonzero(ZONE.act[M + m])[0] for i, m in enumerate(ms)])


def parts_of(n, per, jr=None):          # v27: one element per RADIAL element (its bubbles, all m) | one dense interface = vertex+trace
    isv = np.zeros(nj, bool)      # (S1) "interiors of different elements do not couple" is ASSERTED by certify2 on L's pattern;
    for (_, _), j in core.basis.vertex_idx.items(): isv[j] = True     # on failure (--parts one) the 90 single-element
    isv[np.asarray(core.basis.trace_idx)] = True                       # partition is used (always valid, m = 1)
    jr = np.arange(n) % nj if jr is None else jr
    if a.parts == 'one':
        return dict(elems=[np.where(~isv[jr])[0]], iface=[np.where(isv[jr])[0]])
    eo = np.array([core.basis.elem_of(j) for j in range(nj)])
    els = [np.where((~isv[jr]) & (eo[jr] == e))[0] for e in sorted(set(eo[~isv]))]
    return dict(elems=[e for e in els if len(e)], iface=[np.where(isv[jr])[0]])


def smin_bounds(n1, ninf):     # ||A^-1||_2 <= sqrt(||A^-1||_1 ||A^-1||_inf)
    return 1.0/float(C.up(np.sqrt(n1*ninf), 2))


def both(Lr, parts, UB, VB, CB, Ur, Vr, tag, rho_inf=0.0, rho_1=0.0):
    t = time.time()
    o = C.border_certify(Lr, parts, UB, VB, CB, Urad=Ur, Vrad=Vr, **kw)
    oT = C.border_certify(Lr.T.tocsr(), parts, VB.T, UB.T, CB.T, Urad=Vr.T, Vrad=Ur.T, **kw)   # M^T = [[L^T, V^T], [U^T, C^T]]
    import flint
    s = flint.arb(o['s_mid'][0][0], o['s_rad'][0][0]); sT = flint.arb(oT['s_mid'][0][0], oT['s_rad'][0][0])
    r = dict(block=tag, n=Lr.shape[0], s=str(s), sT=str(sT), s_overlap=bool(s.overlaps(sT)), excl0=bool(not s.contains(0)),
             s_abs_low=float(abs(s).lower().mid())*(1 - 1e-12), Linv_inf=o['bound_L'], Linv_1=oT['bound_L'],
             Minv_inf=o['bound'], Minv_1=oT['bound'], smin_L_low=smin_bounds(oT['bound_L'], o['bound_L']),
             smin_M_low=smin_bounds(oT['bound'], o['bound']), modes=o['enclose_modes'] + oT['enclose_modes'],
             max_dW=o['max_dW'], max_dLam=o['max_dLam'], t=time.time() - t,
             nparts=len(parts['elems']), n_iface=len(parts['iface'][0]), rss_GB=C.rss_gb())
    if a.bm is not None and (rho_inf > 0 or rho_1 > 0):     # 146 Lemma T: L* = L_tr + Delta, ||Delta||_inf <= rho_inf, ||Delta||_1 <= rho_1 (w = 1)
        def neu(beta, rho):
            th = float(C.up(beta*rho, 2)); return (float(C.up(beta/(1 - th), 3)) if th < 1 else float('inf')), th
        LiI, thI = neu(o['bound_L'], rho_inf); Li1, th1 = neu(oT['bound_L'], rho_1)
        MiI, _ = neu(o['bound'], rho_inf); Mi1, _ = neu(oT['bound'], rho_1)
        Wmax = float(C.up(max(o['max_W']) + max(o['max_dW']), 2)); Vl1 = float(C.up(np.abs(VB).sum() + np.abs(Vr).sum(), 3))
        ds = float(C.up(Vl1*LiI*rho_inf*Wmax, 4))                       # |s* - s_tr| <= |V|_1 ||L*^-1|| ||Delta|| ||W||
        s2 = flint.arb(o['s_mid'][0][0], o['s_rad'][0][0] + ds)
        r.update(trunc=dict(rho_inf=rho_inf, rho_1=rho_1, theta_inf=thI, theta_1=th1, ds=ds), s=str(s2), excl0=bool(not s2.contains(0)),
                 s_abs_low=float(abs(s2).lower().mid())*(1 - 1e-12), Linv_inf=LiI, Linv_1=Li1, Minv_inf=MiI, Minv_1=Mi1,
                 smin_L_low=(smin_bounds(Li1, LiI) if np.isfinite(LiI*Li1) else 0.0),
                 smin_M_low=(smin_bounds(Mi1, MiI) if np.isfinite(MiI*Mi1) else 0.0))
    return r


def report(r, Lr, UB, VB, CB):
    if a.svd:
        t = time.time(); Ld = Lr.toarray(); sv = np.linalg.svd(Ld, compute_uv=False)
        Md = np.block([[Ld, UB], [VB, CB]]); svM = np.linalg.svd(Md, compute_uv=False); del Ld, Md
        r.update(svd_L=[float(sv[-1]), float(sv[-2])], svd_M=[float(svM[-1]), float(svM[-2])], t_svd=time.time() - t)
    print(json.dumps(r, default=float), flush=True); return r


def post_check(Lx, fac=1):      # sparse block + its copies inside certinv2 (abs, transpose, realify): ~ 4 x 12 B/nnz
    gb = fac*Lx.nnz*12*4/1e9 + C.rss_gb()
    print(json.dumps(dict(stage='memory check (post-assembly)', nnz=Lx.nnz, GB_est=gb, cap=a.mem_cap)), flush=True)
    if gb > a.mem_cap:
        print(json.dumps(dict(stage='REFUSED', reason='post-assembly model %.1f GB > cap' % gb)), flush=True); sys.exit(5)


def pick_bm(BB, k):
    bm0 = a.bm
    if bm0 is None and not a.profile_only:
        bmv = None
    else:
        t = time.time(); rho, Dm = BB.drop_profile(core, c, Om, k)
        fac = 1 if k == 0 else 2
        if bm0 in (None, 'auto'):
            ok = [b for b in range(len(rho)) if fac*rho[b] <= a.bm_rho]; bmv = ok[0] if ok else 2*M
        else:
            bmv = int(bm0)
        print(json.dumps(dict(stage='drop profile k=%d' % k, bm=bmv, rho_at_bm=fac*float(rho[bmv]),
                              rho_by_bm={b: fac*float(rho[b]) for b in range(0, 2*M + 1, max(1, M//8))},
                              max_by_d={d: float(Dm[d]) for d in range(0, 2*M + 1, max(1, M//8))}, t=time.time() - t)), flush=True)
        if a.profile_only: return bmv
    N = (M if k == 0 else 2*(M + 1))*nj
    gi = (3*len(core.basis.nodes))*(M if k == 0 else 2*(M + 1))                      # interface dofs (vertex + trace)
    gb = 6*gi**2*8/1e9 + 16*N*nj*8/1e9                                               # dense interface objects + element slabs
    print(json.dumps(dict(stage='memory model (pre-assembly, excl. the sparse block) k=%d' % k, bm=bmv, N=N, n_iface=gi,
                          GB_est=gb, cap=a.mem_cap)), flush=True)
    if gb > a.mem_cap:
        print(json.dumps(dict(stage='REFUSED', reason='memory model %.1f GB > cap %.1f GB' % (gb, a.mem_cap))), flush=True)
        sys.exit(5)
    return bmv


out = []
ks = [int(v) for v in a.ks.split(',')]
if 0 in ks and a.profile_only: pick_bm(__import__('b8_block'), 0)
if 1 in ks and a.profile_only: pick_bm(__import__('b8_block'), 1)
if a.profile_only: ks = []
if 0 in ks:     # ---------------- k = 0, drag border
    import b8_block as BB                               # v27: memory-lean packed assembly (= gal_jac.block, selftest)
    tA = time.time()
    cf = None if not a.cache else os.path.join(a.cache, 'k0_%s_%s_%s_bm%s.npz' % (os.path.basename(a.x), size.replace(',', '-'), mode, a.bm))
    if cf and os.path.exists(cf):
        zc = np.load(cf, allow_pickle=True); L0p = sp.csr_matrix((zc['d'], zc['i'], zc['p']), shape=tuple(zc['sh']))
        UB, VB, CB = zc['UB'], zc['VB'], np.eye(1); drop0 = zc['drop0']; ex0 = dict(dcol=zc['dcol']); a.bm = zc['bm'][()]
        D_imag, lostU, inv_def, elim = float(zc['D_imag']), float(zc['lostU']), float('nan'), str(zc['elim'])
        print(json.dumps(dict(stage='k0 loaded from cache', f=cf)), flush=True)
    else:
        a.bm = pick_bm(BB, 0)
        L0d, drop0, ex0 = BB.packed_block(core, c, Om, 0, bm=a.bm, drag_border=False)
        Uc, Vc = bc.bordered_k0(core); ti0 = int(np.asarray(core.basis.trace_idx)[0])
        u = np.zeros(nm*nj, complex); v = Vc.ravel().astype(complex)
        for mo in range(nm):
            if mo != M: u[mo*nj + ti0] = Uc[mo, ti0]
        rows, cols, vals = [], [], []
        for m in range(1, M + 1):
            for j in range(nj):
                rows += [(M + m)*nj + j, (M - m)*nj + j]; cols += [(m - 1)*nj + j]*2; vals += [1j, -1j]
        Q0 = sp.csr_matrix((vals, (rows, cols)), shape=(nm*nj, M*nj))
        sel = np.concatenate([np.arange((M + m)*nj, (M + m + 1)*nj) for m in range(1, M + 1)])
        inv_def = float('nan')                                   # checked at small size in b8_block selftest
        Up = u[sel].imag[:, None]; vQ = (Q0.T @ v)[None, :]
        D_imag = float(np.abs(vQ.imag).max()/max(np.abs(vQ.real).max(), 1e-300)); Vp = vQ.real
        lostU = float(np.abs(u - Q0 @ Up[:, 0]).max()/np.abs(u).max()) if np.abs(u).max() > 0 else 0.0
        UB, VB, CB = Up, -Vp, np.eye(1)
        elim = 'b8_block selftest (L0^D - L0 = u v^T through gal_jac, small size)'   # v27: one assembly only (cost)
        L0p = sp.csr_matrix(L0d); del L0d
        post_check(L0p)
        print(json.dumps(dict(stage='k0 assembled', n=L0p.shape[0], nnz=L0p.nnz, drop_max=float(drop0.max()), t=time.time() - tA,
                              rss_GB=C.rss_gb())), flush=True)
    if cf and not os.path.exists(cf):
        os.makedirs(a.cache, exist_ok=True)
        np.savez(cf, d=L0p.data, i=L0p.indices, p=L0p.indptr, sh=np.array(L0p.shape), UB=UB, VB=VB, drop0=drop0, dcol=ex0['dcol'],
                 bm=np.array(a.bm, dtype=object), D_imag=D_imag, lostU=lostU, elim=elim)
    jr0 = None
    if ZONE is not None:
        kp = zone_keep(0); jr0 = kp % nj
        L0p = L0p[kp][:, kp]; UB = UB[kp]; VB = VB[:, kp]; drop0 = drop0[kp]; ex0 = dict(ex0, dcol=np.asarray(ex0['dcol'])[kp])
    r = both(L0p, parts_of(L0p.shape[0], nj, jr0), UB, VB, CB, 4*C.U*np.abs(UB), 4*C.U*np.abs(VB), 'k=0 drag',
             rho_inf=float(drop0.max()), rho_1=float(ex0['dcol'].max()))
    r.update(elim_check=elim, fixS_invariance=inv_def, drag_imag_rel=D_imag, U_outside_fixS=lostU, bm=a.bm, drop_rowsum_max=float(drop0.max()))
    out.append(report(r, L0p, UB, VB, CB))
if 1 in ks:     # ---------------- k = 1, phase border (gamma)
    import b8_block as BB
    tA = time.time()
    a.bm = pick_bm(BB, 1)
    L1s, drop1, ex1 = BB.packed_block(core, c, Om, 1, bm=a.bm)          # v27 lean (= gal_jac.block(1,1) packed; selftest)
    L1s = sp.csr_matrix(L1s); post_check(L1s, 4)
    n1 = (M + 1)*nj
    rows, cols, vals = [], [], []
    for m in range(0, M + 1):
        for j in range(nj):
            rows.append((M + m)*nj + j); cols.append(m*nj + j); vals.append(1.0)
            if m: rows.append((M - m)*nj + j); cols.append(m*nj + j); vals.append(1.0)
    Q1 = sp.csr_matrix((np.array(vals, complex), (rows, cols)), shape=(nm*nj, n1))
    sel = np.arange(M*nj, nm*nj)
    inv_def = float('nan')                                   # b8_block selftest
    print(json.dumps(dict(stage='k1 assembled', n=2*n1, nnz=2*L1s.nnz, drop_max=float(drop1.max()), t=time.time() - tA,
                          rss_GB=C.rss_gb())), flush=True)
    u1 = J._domega(core, c, real=False, Om=Om)[K + 1].ravel()
    u1s = u1[sel]; lostU = float(np.abs(u1 - Q1 @ u1s).max()/np.abs(u1).max())
    ref = gc.PHASE_REF[gc.size_str(size)][K + 1].ravel()          # phase = Im vdot(ref_1, c_1)
    aco = np.asarray(Q1.T @ np.conj(ref)).ravel()                  # sum conj(ref) c = a . z
    jr1 = None
    if ZONE is not None:
        kp = zone_keep(1); jr1 = np.concatenate([kp % nj]*2)
        L1s = L1s[kp][:, kp]; u1s = u1s[kp]; aco = aco[kp]
    Lr = C.realify(L1s)
    UB = np.concatenate([u1s.real, u1s.imag])[:, None]; VB = -np.concatenate([aco.imag, aco.real])[None, :]
    r = both(Lr, parts_of(Lr.shape[0], nj, jr1), UB, VB, np.eye(1), 4*C.U*np.abs(UB), 4*C.U*np.abs(VB), 'k=1 phase (gamma)',
             rho_inf=float(C.up(2*drop1.max(), 2)), rho_1=float(C.up(2*ex1['dcol'].max(), 2)))
    r.update(fixS_invariance=float(inv_def), U_outside_fixS=lostU)
    out.append(report(r, Lr, UB, VB, np.eye(1)))
if a.out:
    json.dump(out, open(a.out, 'w'), default=float, indent=1)

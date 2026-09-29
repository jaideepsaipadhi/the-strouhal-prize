"""sandbox driver: python3 lowk_test.py N K [r1=0.044] [r2=1.0] [dec=0.45] [what=BJ,B1,B2,SGS,TL,KHI]"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lowk_lib as L
import spec_core, spec_newton as SN
a = sys.argv[1:]
N = int(a[0]); K = int(a[1]); r1 = float(a[2]) if len(a) > 2 else 0.044; r2 = float(a[3]) if len(a) > 3 else 1.0
dec = float(a[4]) if len(a) > 4 else 0.45; what = (a[5] if len(a) > 5 else 'BJ,B1,B2,SGS,TL').split(',')
S0 = spec_core.Spec(24, 25, 2); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x = spec_core.prolong(S0, np.load('/root/cyl/prod/orbit65_N24_Np25_K2.npy'), S)
p, o, Dg, Om, Re = S.unpack(x)
Hp, Ho = np.fft.fft(p, axis=0)/S.NT, np.fft.fft(o, axis=0)/S.NT; kl = list(S.kt)
mx = lambda h: np.abs(h).max()
w0 = mx(Ho[0]); sh = {1: (Hp[1]/mx(Ho[1]), Ho[1]/mx(Ho[1])), 0: (Hp[2]/mx(Ho[2]), Ho[2]/mx(Ho[2]))}
print("raw orbit |om_k|/|om_0|:", [round(mx(Ho[kl.index(k)])/w0, 4) for k in range(K+1)])
if r1 > 0:        # realistic amplitudes: |om_1| = r1|om_0|, |om_2| = r2|om_1|, then dec per step; shapes of k=1 (odd) / k=2 (even)
    for k in range(1, K+1):
        amp = r1*w0*(1 if k == 1 else r2*dec**(k-2)); fp, fo = sh[k % 2]
        ph = np.exp(1j*0.7*k)
        for H, f in ((Hp, fp), (Ho, fo)):
            H[kl.index(k)] = amp*f*ph; H[kl.index(-k)] = np.conj(amp*f*ph)
    p = np.real(np.fft.ifft(Hp*S.NT, axis=0)); o = np.real(np.fft.ifft(Ho*S.NT, axis=0))
    x = S.pack(p, o, Dg, Om, 65.0)
x = SN.S_proj(S, x); o = S.unpack(x)[1]; Ho = np.fft.fft(o, axis=0)/S.NT
print("state |om_k|/|om_0|:", [round(mx(Ho[kl.index(k)])/w0, 4) for k in range(K+1)])
w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np; w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
t = time.time(); D = L.build(S, x, ph); Jb = L.bordered(D); print("n=%d build %.1fs" % (D['n'], time.time()-t), flush=True)
# forward check of the core matrix against FD of resid
rng = np.random.default_rng(0); y = rng.standard_normal(D['n']); dx = D['post'](y); h = 1e-6/np.abs(dx).max()
xx = np.concatenate([dx, np.zeros(3)])
Jfd = (S.resid(x+h*xx, 'fixRe', 0.0, ph, 65.0) - S.resid(x-h*xx, 'fixRe', 0.0, ph, 65.0))/(2*h)
e = D['pre'](Jfd[:2*S.nf]) - D['A'] @ y; print("forward check rel %.1e" % (np.abs(e).max()/np.abs(D['A'] @ y).max()))
out = {}
BJ = L.BlockSolver(D, 0)
def rep(name, v): out[name] = v; print("  %-22s rho = %s" % (name, " ".join("%.4f" % u for u in v)), flush=True)
if 'BJ' in what: t = time.time(); rep('BJ', L.rho(Jb, BJ.solve)); print("    (%.1fs)" % (time.time()-t))
for b in (1, 2, 3):
    if 'B%d' % b in what and b < K: rep('BAND%d' % b, L.rho(Jb, L.BlockSolver(D, b).solve))
if 'SGS' in what: rep('SGS', L.rhoE(L.sgs_E(D, Jb, BJ)))
if 'LOW' in what:
    for klo in (2, 3):
        if klo <= K: rep('exact k<%d + BJ' % klo, L.rho(Jb, L.BlockSolver(D, 0, klo=klo).solve))
if 'TL' in what:
    for (nxi, mph, Kc) in ((4, 2, K), (8, 4, K), (12, 6, K), (8, 4, 2)):
        Z = L.coarse_basis(D, S, nxi, mph, Kc); E, nc = L.twolevel_E(D, Jb, BJ, Z)
        rep('TL xi%d m%d Kc%d (nc=%d)' % (nxi, mph, Kc, nc), L.rhoE(E))
if 'TLB' in what:     # two-level with BAND1 smoother
    B1 = L.BlockSolver(D, 1)
    for (nxi, mph, Kc) in ((8, 4, K), (12, 6, K)):
        Z = L.coarse_basis(D, S, nxi, mph, Kc); E, nc = L.twolevel_E(D, Jb, B1, Z)
        rep('TL+B1 xi%d m%d (nc=%d)' % (nxi, mph, nc), L.rhoE(E))
if 'SMIN' in what:
    for k in range(min(K, 4)+1):
        s, s0 = L.block_smin(D, k); print("  block k=%d  equilibrated sigma_min..: %s  sigma_max %.2e" % (k, " ".join("%.1e" % v for v in s), s0))
if 'DEF' in what:
    for m in [int(v) for v in os.environ.get("MS","4,8,16,32").split(",")]:
        E, nc, w = L.deflation_E(D, Jb, BJ, m); rep('DEFL m=%d (nc=%d)' % (m, nc), L.rhoE(E))
if 'TL' in what or 'DEF' in what: pass
if 'SVD' in what:
    for (r, Kc) in ((2, 1), (4, 2), (8, 2), (8, K), (16, 2)):
        Z = L.svd_coarse(D, r, Kc); E, nc = L.galerkin_E(D, Jb, BJ, Z); rep('SVD r%d Kc%d (nc=%d)' % (r, Kc, nc), L.rhoE(E))
if 'SPEC' in what:
    Nn = Jb.shape[0]; n = D['n']
    E = L.spla.LinearOperator((Nn, Nn), matvec=lambda v: v - BJ.solve(Jb @ v), dtype=float)
    w, V = L.spla.eigs(E, k=40, which='LM', tol=1e-6, maxiter=5000)
    o = np.argsort(-np.abs(w)); w, V = w[o], V[:, o]
    print("  |eig(E_BJ)| top 40:", " ".join("%.2f" % v for v in np.abs(w)))
    for t in (1.0, 0.5, 0.25): print("   count |lam|>%.2f: %d" % (t, (np.abs(w) > t).sum()))
    for i in range(0, 12, 2):
        e = [np.linalg.norm(V[D['off'][k]:D['off'][k]+D['sz'][k], i])**2 for k in range(K+1)]; e = np.array(e)/sum(e)
        print("   eig %5.2f%+.2fi  harmonic energy:" % (w[i].real, w[i].imag), " ".join("%.2f" % v for v in e))
    # also spectrum of the Jacobi operator with r1 scaled: is it the near-singular blocks? relative residual of block eqs
if 'TRUNC' in what:
    Nn = Jb.shape[0]; n = D['n']
    E = L.spla.LinearOperator((Nn, Nn), matvec=lambda v: v - BJ.solve(Jb @ v), dtype=float)
    w, V = L.spla.eigs(E, k=48, which='LM', tol=1e-6, maxiter=5000)
    o = np.argsort(-np.abs(w)); V = V[:n, o]
    for m in (16, 32, 48):
        for Kc in (1, 2, 3, K):
            if Kc > K: continue
            Z = np.concatenate([V[:, :m].real, V[:, :m].imag], 1); Z[D['off'][Kc]+D['sz'][Kc]:] = 0 if Kc < K else Z[D['off'][Kc]+D['sz'][Kc]:]
            Z, sv, _ = np.linalg.svd(Z, full_matrices=False); Z = Z[:, sv > 1e-8*sv[0]]
            Et, nc = L.galerkin_E(D, Jb, BJ, Z); rep('eigZ m%d trunc k<=%d (nc=%d)' % (m, Kc, nc), L.rhoE(Et))
if 'NULL0' in what:
    A = D['A']; o0, s0 = D['off'][0], D['sz'][0]; B = A[:s0, :s0].copy()
    rr = 1/np.abs(B).max(1); B *= rr[:, None]; c = 1/np.abs(B).max(0); B *= c[None]
    U_, s, Vt = np.linalg.svd(B); v = c*Vt[-1]; u = U_[:, -1]/rr
    m0 = s0//2; Q = D['pc']._Q(0); z = Q @ v; Nx, Np = S.Nx, S.Np
    zp = z[:Nx*Np].reshape(Nx, Np); zo = z[Nx*Np:].reshape(Nx, Np)
    print("  B0 sigma_min %.1e ; null vec |psi| by xi-node:" % s[-1], " ".join("%.1e" % v for v in np.abs(zp).max(1)[::4]))
    print("     |om| by xi-node:", " ".join("%.1e" % v for v in np.abs(zo).max(1)[::4]))
    print("     psi phi-variation (max-min over phi at mid xi): %.2e" % np.ptp(zp[Nx//2]))
    Ub = D['U'][:s0]; print("     |cos(null left vec, border cols U)|:", [round(abs(u @ Ub[:, i])/np.linalg.norm(u)/max(np.linalg.norm(Ub[:, i]), 1e-300), 3) for i in range(3)])
    print("     |cos(null right vec, border rows V)|:", [round(abs(D['V'][i, :s0] @ v)/np.linalg.norm(v)/max(np.linalg.norm(D['V'][i, :s0]), 1e-300), 3) for i in range(3)])
if 'PG' in what:
    for (r, Kc) in ((1, 0), (2, 0), (1, K), (2, K), (4, K), (8, K)):
        W, Z, sig = L.svd_pg(D, r, Kc); E, nc = L.pg_E(D, Jb, BJ, W, Z)
        rep('PG r%d Kc%d (nc=%d)' % (r, Kc, nc), L.rhoE(E))
if 'NORM' in what:
    n = D['n']; A = D['A']; c = 1/np.abs(A).max(0); c = np.concatenate([c, np.ones(3)])
    GJ = np.eye(Jb.shape[0]) - np.column_stack([BJ.solve(Jb[:, i]) for i in range(Jb.shape[0])])
    for m in [int(v) for v in os.environ.get("MS", "16,32").split(",")]:
        Zb, w = L.spectral_Z(D, Jb, BJ, m); E1 = L.dense_E1(D, Jb, BJ, Zb)
        for nm, d in (('unit', np.ones_like(c)), ('colscale', c)):
            Es = E1/d[:, None]*d[None, :]; Gs = GJ/d[:, None]*d[None, :]
            n1 = np.abs(Es).sum(0).max(); ninf = np.abs(Es).sum(1).max(); n2 = np.linalg.norm(Es, 2)
            E2 = Es @ Es; E4 = E2 @ E2
            print("  m=%d %-8s rho(E1)=%.3f |E1|_1=%.2e |E1|_inf=%.2e |E1|_2=%.2e  |E1^2|_2^(1/2)=%.2e |E1^4|_2^(1/4)=%.2e | BJ: |G|_2=%.2e" % (
                m, nm, np.abs(np.linalg.eigvals(E1)).max(), n1, ninf, n2, np.linalg.norm(E2, 2)**.5, np.linalg.norm(E4, 2)**.25, np.linalg.norm(Gs, 2)), flush=True)
if 'NDIAG' in what:
    n = D['n']; Zb, w = L.spectral_Z(D, Jb, BJ, 32); E1 = L.dense_E1(D, Jb, BJ, Zb)
    print("  |E1 ff|_2=%.2e |E1 f<-b|_2=%.2e |E1 b<-f|_2=%.2e |E1 bb|=%.2e" % tuple(np.linalg.norm(X, 2) for X in (E1[:n, :n], E1[:n, n:], E1[n:, :n], E1[n:, n:])))
    Ef = E1[:n, :n]; print("  rho(E1 ff)=%.3f  |Eff^4|^(1/4)=%.2e" % (np.abs(np.linalg.eigvals(Ef)).max(), np.linalg.norm(np.linalg.matrix_power(Ef, 4), 2)**.25))
    off, sz = D['off'], D['sz']
    G = np.array([[np.linalg.norm(Ef[off[k]:off[k]+sz[k], off[q]:off[q]+sz[q]], 2) for q in range(K+1)] for k in range(K+1)])
    print("  block 2-norms of E1 (rows k, cols q):\n", np.array2string(G, precision=2))
    # per-field and per-xi-node row norms inside the worst block
    col = np.abs(Ef).sum(0); i = col.argmax(); k = max(kk for kk in range(K+1) if off[kk] <= i)
    loc = i - off[k]; d = sz[k] // (2 if k else 1); f = (loc % d) >= d//2
    print("  worst column: harmonic %d, %s part, field %s, local idx %d" % (k, 'Im' if (k and loc >= d) else 'Re', 'om' if f else 'psi', loc % (d//2)))
if 'RES' in what:
    N = Jb.shape[0]; rr = 1/np.abs(Jb).max(1)
    JM = np.column_stack([Jb @ BJ.solve(np.eye(N)[:, i]) for i in range(N)]); Gr = np.eye(N) - JM
    Js = rr[:, None]*Jb
    for m in (0, 16, 32, 64):
        if m:
            Zb, w = L.spectral_Z(D, Jb, BJ, m)
            Y, _ = np.linalg.qr(Js @ Zb)          # scaled-residual space LS coarse correction: orthogonal projector
            Pp = np.eye(N) - Y @ Y.T
            R1 = Gr @ (Pp*(1/rr)[None, :]*rr[:, None]) if False else None
            # residual iteration in scaled residual s = rr*r:  s <- (I - Js M Dr^-1) (I - Y Y^T) s
            Gs = rr[:, None]*Gr/rr[None, :]
            R1 = Gs @ Pp
        else:
            R1 = rr[:, None]*Gr/rr[None, :]
        ev = np.abs(np.linalg.eigvals(R1)).max()
        print("  resid-space m=%2d  rho=%.3f  |.|_2=%.2e  |.^4|^(1/4)=%.2e  |.^8|^(1/8)=%.2e  |.|_inf=%.2e" % (m, ev, np.linalg.norm(R1, 2),
              np.linalg.norm(np.linalg.matrix_power(R1, 4), 2)**.25, np.linalg.norm(np.linalg.matrix_power(R1, 8), 2)**.125, np.abs(R1).sum(1).max()), flush=True)
if 'GDIAG' in what:
    N = Jb.shape[0]; n = D['n']; rr = 1/np.abs(Jb).max(1)
    Gs = np.eye(N) - rr[:, None]*np.column_stack([Jb @ BJ.solve(np.eye(N)[:, i]) for i in range(N)])/rr[None, :]
    print("  |Gs ff|=%.2e |Gs f<-b|=%.2e |Gs b<-f|=%.2e" % (np.linalg.norm(Gs[:n, :n], 2), np.linalg.norm(Gs[:n, n:], 2), np.linalg.norm(Gs[n:, :n], 2)))
    u, s, vt = np.linalg.svd(Gs[:n, :n]); print("  top sv:", " ".join("%.1e" % v for v in s[:8]))
    off, sz = D['off'], D['sz']; pc = D['pc']; Nx, Np = S.Nx, S.Np
    for vec, nm in ((u[:, 0], 'left(row)'), (vt[0], 'right(col)')):
        i = np.abs(vec).argmax(); k = max(kk for kk in range(K+1) if off[kk] <= i); loc = i - off[k]; d = sz[k]//(2 if k else 1); loc %= d
        half = d//2; f = 'om' if loc >= half else 'psi'; loc %= half; nodes_per_xi = half//Nx
        print("   top %s vec peaks: harmonic %d field %s xi-node %d (of %d)" % (nm, k, f, loc//nodes_per_xi, Nx))
if 'SAVE' in what: np.save('state_N%d_K%d_r%g.npy' % (N, K, r1), x); print("saved")
if 'BJC' in what:
    BJc = L.BlockSolverC(D); rep('BJ complex L_k', L.rho(Jb, BJc.solve))
    for m in (16, 32):
        Nn = Jb.shape[0]; E = L.spla.LinearOperator((Nn, Nn), matvec=lambda v: v - BJc.solve(Jb @ v), dtype=float)
        w, Vv = L.spla.eigs(E, k=m, which='LM', tol=1e-6, maxiter=5000); Z, sv, _ = np.linalg.svd(np.concatenate([Vv.real, Vv.imag], 1), full_matrices=False)
        Zz = Z[:, sv > 1e-8*sv[0]]; Et, nc, _w = L.deflation_E(D, Jb, BJc, m); rep('DEFL(BJc) m=%d' % m, L.rhoE(Et))
if 'POW' in what:
    Nn = Jb.shape[0]; BJc = L.BlockSolverC(D); rr = 1/np.abs(Jb).max(1); cs = np.concatenate([1/np.abs(D['A']).max(0), np.ones(3)])
    Gd = np.eye(Nn) - np.column_stack([BJc.solve(Jb[:, i]) for i in range(Nn)])
    E0 = L.spla.LinearOperator((Nn, Nn), matvec=lambda v: v - BJc.solve(Jb @ v), dtype=float)
    w, Vv = L.spla.eigs(E0, k=64, which='LM', tol=1e-6, maxiter=5000)
    for m in (0, 32, 64):
        if m:
            Z, sv, _ = np.linalg.svd(np.concatenate([Vv[:, :m].real, Vv[:, :m].imag], 1), full_matrices=False); Z = Z[:, sv > 1e-8*sv[0]]
            Pi = Z @ np.linalg.solve(Z.T @ Jb @ Z, Z.T @ Jb); E = Gd @ (np.eye(Nn) - Pi) @ Gd
        else: E = Gd
        for nm, d in (('unit', np.ones(Nn)), ('colscale', cs)):
            Es = (rr[:, None]*(Jb @ E) @ np.linalg.inv(rr[:, None]*Jb)) if d is None else E/d[:, None]*d[None, :]
            s = []; Ep = Es.copy(); p = 1
            for pp in (1, 2, 4, 8, 16):
                while p < pp: Ep = Ep @ Ep; p *= 2
                s.append(L.spla.svds(Ep, k=1, return_singular_vectors=False)[0]**(1/pp))
            print("  m=%2d %-8s |E^p|^(1/p) p=1,2,4,8,16: %s   |E^16|=%.2e" % (m, nm, " ".join("%.2e" % v for v in s), s[-1]**16), flush=True)
if 'SVG' in what:
    Nn = Jb.shape[0]; BJc = L.BlockSolverC(D); cs = np.concatenate([1/np.abs(D['A']).max(0), np.ones(3)])
    Gd = np.eye(Nn) - np.column_stack([BJc.solve(Jb[:, i]) for i in range(Nn)])
    for nm, d in (('unit', np.ones(Nn)), ('colscale', cs)):
        s = np.linalg.svd(Gd/d[:, None]*d[None, :], compute_uv=False)
        print("  G=I-P_BJc^-1 J  %-8s sigma_1=%.2e  #sigma>1: %d  >0.5: %d  >0.25: %d  (n=%d)  sigma_{r+1} r=32,64,128,256,512: %s" % (nm, s[0], (s > 1).sum(), (s > .5).sum(), (s > .25).sum(), Nn,
              " ".join("%.2f" % s[r] for r in (32, 64, 128, 256, 512))), flush=True)
if 'SVPSI' in what:
    Nn = Jb.shape[0]; BJc = L.BlockSolverC(D); n = D['n']
    Gd = np.eye(Nn) - np.column_stack([BJc.solve(Jb[:, i]) for i in range(Nn)])
    isps = np.zeros(Nn, bool)
    for k in range(K+1):
        o, d = D['off'][k], D['sz'][k]; parts = 2 if k else 1; h = d//parts; mf = h//2
        for p in range(parts): isps[o+p*h: o+p*h+mf] = True
    for sp_ in (1e-1, 1e-2, 1e-3, 1e-4):
        d = np.where(isps, sp_, 1.0); d[n:] = 1.0
        s = np.linalg.svd(Gd*d[:, None]/d[None, :], compute_uv=False)
        print("  psi-weight %.0e: sigma_1=%.2e #>1: %d #>0.5: %d" % (sp_, s[0], (s > 1).sum(), (s > .5).sum()), flush=True)

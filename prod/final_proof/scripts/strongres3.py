"""strongres3.py -- 185 (a): basis-independent residual ||P F(x)|| (L2 mod gradients) of a Galerkin orbit, WEAK form
(no derivative of F: the strong residual of a C^2 piecewise polynomial has node distributions).  For each (k,m):
  ||P F_{k,m}|| = sup_phi <F, grad^perp(phi e^{im th})> / ||grad phi||,  phi in P1 hats on s = log r (Dirichlet at r=1, R),
  = sqrt(b^H Kst^{-1} b);  converges from below as Ns grows.  Full untruncated products (Kout=2K, Mout=2M).
usage: NS=2000 python3 strongres3.py x.npz SIZE [Kt Mt]"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import numpy as np, gal_core as gc, gal_fourier as gf, scipy.sparse as sp, scipy.sparse.linalg as sla
f, size = sys.argv[1], sys.argv[2]
d = np.load(f, allow_pickle=True); x = d['x']; gc.set_re(float(os.environ.get('GAL_RE', 65)))
c, Om = gc.unpack_x(x, size); core = gc._core_for(size); K, M = core.K, core.M
if len(sys.argv) > 4: c = gf.resize(gf.resize(c, int(sys.argv[3]), int(sys.argv[4])), K, M)
K2, M2 = 2*K, 2*M; kv = gf.kvec(K2)[:, None, None]; mv2 = gf.mvec(M2)[None, :, None]
Ns = int(os.environ.get('NS', '2000')); S = np.log(float(os.environ.get('RMAX', '100'))); sn = np.linspace(0, S, Ns+1); h = sn[1]-sn[0]   # elements
gq, gw = np.polynomial.legendre.leggauss(4)
sq = (sn[:-1, None] + (gq[None, :]+1)*h/2).ravel(); wqs = np.tile(gw*h/2, Ns); el = np.repeat(np.arange(Ns), 4)
xi = ((sq - sn[el])/h)                                  # local coord in [0,1]: phi_left = 1-xi, phi_right = xi
rq = np.exp(sq)
def F(rr):
    ur, ut, z, z1 = core.fields(c, rr); br, bt, bz, bz1 = core.base_fields(rr)
    P = lambda a: gf.resize(a, K2, M2)
    ur, ut, z, z1, br, bt, bz, bz1 = map(P, (ur, ut, z, z1, br, bt, bz, bz1))
    Ur, Ut, Z, Z1 = ur+br, ut+bt, z+bz, z1+bz1; ri = (1/rr)[None, None, :]
    return (1j*Om*kv*ur + core.nu*1j*mv2*Z*ri - gf.product(Z, Ut, K2, M2),
            1j*Om*kv*ut - core.nu*Z1 + gf.product(Z, Ur, K2, M2))
nk, nm = 2*K2+1, 2*M2+1
b = np.zeros((nk, nm, Ns+1), complex); cU = np.zeros((nk, nm, Ns+1), complex); FF = np.zeros((nk, nm))
for a in range(0, len(sq), 400):
    sl_ = slice(a, a+400); rr = rq[sl_]; Fr, Ft = F(rr)
    w = (wqs[sl_]*rr)[None, None, :]; e_ = el[sl_]; x_ = xi[sl_]
    # <F, grad^perp phi>: 2pi * int ( F_r * conj(i m phi / r) + F_th * conj(-phi_s / r) ) r^2 ds  (phi real)
    for side, phi, dphi, idx in ((0, 1-x_, -np.ones_like(x_)/h, e_), (1, x_, np.ones_like(x_)/h, e_+1)):
        integ = (Fr*(-1j*mv2)*phi[None, None, :] - Ft*dphi[None, None, :])*w*2*np.pi
        np.add.at(b, (slice(None), slice(None), idx), 0) if False else None
        for j in np.unique(idx): b[:, :, j] += integ[..., idx == j].sum(-1)
        cint = (Fr*dphi[None, None, :] - 1j*mv2*Ft*phi[None, None, :])*(wqs[sl_]*rr)[None, None, :]*2*np.pi   # <F, grad(phi e^{im th})>
        for j in np.unique(idx): cU[:, :, j] += cint[..., idx == j].sum(-1)
    FF += ((np.abs(Fr)**2 + np.abs(Ft)**2)*(wqs[sl_]*rr**2)[None, None, :]*2*np.pi).sum(-1)
b = b[:, :, 1:-1]                                       # Dirichlet
n = Ns-1; Kd = (sp.diags([2*np.ones(n), -np.ones(n-1), -np.ones(n-1)], [0, 1, -1])/h)
Md = sp.diags([4*np.ones(n), np.ones(n-1), np.ones(n-1)], [0, 1, -1])*h/6
kk = np.abs(gf.kvec(K2)); mm = np.abs(gf.mvec(M2)); e_in = e_tk = e_tm = 0.0; u_in = u_t = 0.0
Qall = np.zeros((nk, nm, Ns+1), complex) if os.environ.get('ELEM') else None
kin_lo = np.zeros(K+1); kin_up = np.zeros(K+1)
for j, mval in enumerate(gf.mvec(M2)):
    lu = sla.splu(((Kd + mval**2*Md)*2*np.pi).tocsc())
    B = b[:, j, :]; sol = np.array([lu.solve(B[i].real) + 1j*lu.solve(B[i].imag) for i in range(nk)])
    en = np.real(np.sum(B.conj()*sol, axis=1))                   # lower bound (sup over hats), tau-average Parseval (no extra 2pi)
    # UPPER bound: ||P F||^2 <= min_q ||F - grad(q e^{im th})||^2, q in P1 hats on [0,S] (no BC)
    nn = Ns+1; KdU = sp.diags([np.r_[1, 2*np.ones(nn-2), 1], -np.ones(nn-1), -np.ones(nn-1)], [0, 1, -1])/h
    MdU = sp.diags([np.r_[2, 4*np.ones(nn-2), 2], np.ones(nn-1), np.ones(nn-1)], [0, 1, -1])*h/6
    AU = ((KdU + mval**2*MdU)*2*np.pi + (1e-10/h)*sp.eye(nn)).tocsc(); luU = sla.splu(AU)
    CU = cU[:, j, :]; solU = np.array([luU.solve(CU[i].real) + 1j*luU.solve(CU[i].imag) for i in range(nk)])
    if Qall is not None: Qall[:, j, :] = solU
    up = np.maximum(FF[:, j] - np.real(np.sum(CU.conj()*solU, axis=1)), 0)
    if abs(mval) <= M:
        for i in range(nk):
            if kk[i] <= K: kin_lo[kk[i]] += en[i]; kin_up[kk[i]] += up[i]
    for i in range(nk):
        if kk[i] <= K and abs(mval) <= M: u_in += up[i]
        else: u_t += up[i]
    for i in range(nk):
        if kk[i] <= K and abs(mval) <= M: e_in += en[i]
        elif kk[i] > K: e_tk += en[i]
        else: e_tm += en[i]
tag = size + (f" trunc K={sys.argv[3]} M={sys.argv[4]}" if len(sys.argv) > 4 else "")
print(f"{tag}: UPPER ||P F|| in-space <= {np.sqrt(u_in):.4e}  tails <= {np.sqrt(u_t):.4e}  total <= {np.sqrt(u_in+u_t):.4e}   (RMAX={os.environ.get('RMAX','100')})", flush=True)
print(f"{tag}: LOWER ||P F|| in-space = {np.sqrt(e_in):.4e}  tail|k|>K = {np.sqrt(e_tk):.4e}  tail|m|>M = {np.sqrt(e_tm):.4e}  (Ns={Ns})", flush=True)
print("in-space by |k| (lower, upper):", ' '.join(f"k{i}:{np.sqrt(kin_lo[i]):.1e}/{np.sqrt(kin_up[i]):.1e}" for i in range(K+1)), flush=True)

if Qall is not None:
    # per-element indicator: |F - grad(q_opt e^{im th})|^2 integrated over each Galerkin radial element (upper-bound residual field),
    # split in-space / tail.  Local indicator of WHERE the residual lives (the projection is nonlocal; this is the LS residual density).
    nodes = np.asarray(core.basis.nodes); ne = len(nodes)-1
    Ein = np.zeros(ne); Et = np.zeros(ne)
    inS = ((kk <= K)[:, None] & (mm <= M)[None, :])
    for a in range(0, len(sq), 400):
        sl_ = slice(a, a+400); rr = rq[sl_]; Fr, Ft = F(rr); e_ = el[sl_]; x_ = xi[sl_]
        q = Qall[:, :, e_]*(1-x_)[None, None, :] + Qall[:, :, e_+1]*x_[None, None, :]
        qs = (Qall[:, :, e_+1] - Qall[:, :, e_])/h
        d2 = (np.abs(Fr - qs/rr[None, None, :])**2 + np.abs(Ft - 1j*mv2*q/rr[None, None, :])**2)*(wqs[sl_]*rr**2)[None, None, :]*2*np.pi
        ein = (d2*inS[:, :, None]).sum((0, 1)); et = (d2*~inS[:, :, None]).sum((0, 1))
        ie = np.clip(np.searchsorted(nodes, rr, side='right')-1, 0, ne-1)
        np.add.at(Ein, ie, ein); np.add.at(Et, ie, et)
    print("per-element upper-bound residual density (element [a,b]: sqrt(in-space), sqrt(tail)):")
    for i in range(ne): print(f"   el {i:2d} [{nodes[i]:7.3f},{nodes[i+1]:7.3f}]  in {np.sqrt(Ein[i]):.2e}  tail {np.sqrt(Et[i]):.2e}")

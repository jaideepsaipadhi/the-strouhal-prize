"""115 (lr_near): core inverse WITH base flow, per harmonic k, FLOAT / INDICATIVE.
Steady Re=65 proxy base flow (ke_base65.npz, FD psi-omega, log-polar), linearised per harmonic on 1<=r<=R_D,
psi=psi_r=0 at r=1 (wall) and at r=R_D (Dirichlet, legit per 108 Thm 1-D2).  Same discretisation as ke_resolvent/ke2_rho1.
Proxy on the SAME grid: base flow replaced by uniform e1 (psi = r sin th, omega = 0)  ==  106/112's "Oseen about e1" (+wall).
Outputs per k (L2_sigma(D) -> L2(D) velocity norms; data f = curl^perp chi, ||f|| = ||D chi||):
  rho_true = ||C_true||, rho_prox = ||C_prox||, kappa_C = rho_true/rho_prox;
  M_near = || f -> P_D[ f - B u ] ||,  u = C_true f,  B = L(Ubar) - L(e1)  (effective whole-plane-Oseen source amplification:
           C_true f = C_prox(f - B u) on D; the far field at S1 sees the source f - Bu, not f.  Wall single layer NOT included.)
  dist = distance of i k Om to the nearest eigenvalue of L(Ubar) (shift-invert, 3 eigs).
usage: python3 lr_near.py R_D hx Nth k1 k2 ...     (env LR_OM overrides Om)"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ke_resolvent import ops, thom, fields, interp
nu = 2/65; Om = float(os.environ.get('LR_OM', 0.436271))

def Jac(Ufun, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx):
    px, pt, wx, wt = Ufun(X, T); N = len(X); Lap = O['Dxx'] + O['Dtt']
    J11 = sp.diags(np.exp(-2*X))@Lap; J12 = sp.identity(N)
    J21 = sp.diags(wx)@O['Dt'] - sp.diags(wt)@O['Dx'] + sp.diags(pt)@Bx - nu*Bxx
    J22 = sp.diags(1j*k*Om*np.exp(2*X)) + sp.diags(pt)@O['Dx'] - sp.diags(px)@O['Dt'] - nu*Lap
    return J11, J12, J21.astype(complex), J22.astype(complex)

def lanczos(mv, rmv, dim, tol=2e-3, itmax=40, seed=0):
    rng = np.random.default_rng(seed); q = rng.standard_normal(dim) + 0j; q /= np.linalg.norm(q)
    Q = [q]; al = []; be = []; qp = 0*q; b = 0.0; est = []
    for it in range(itmax):
        z = rmv(mv(Q[-1])); a = np.vdot(Q[-1], z).real; z = z - a*Q[-1] - b*qp
        for qq in Q: z -= np.vdot(qq, z)*qq
        al.append(a); b = np.linalg.norm(z); be.append(b)
        Tm = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
        est.append(np.sqrt(max(np.linalg.eigvalsh(Tm).max(), 0)))
        if (len(est) > 3 and abs(est[-1] - est[-2]) < tol*est[-1]) or b < 1e-14: break
        qp = Q[-1]; Q.append(z/b)
    return est[-1]

def run(RD, hx, Nth, ks):
    z = np.load(os.path.join(HERE, 'ke_base65.npz')); xi0, th0, PS, OM = z['xi'], z['th'], z['PS'], z['OM']
    F = fields(xi0, th0, PS, OM)
    def Utrue(X, T):
        Xc = np.minimum(X, xi0[-1])
        return tuple(interp(xi0, th0, F[q], Xc, T) for q in ('px', 'pt', 'wx', 'wt'))
    def Uprox(X, T):
        r = np.exp(X); return (r*np.sin(T), r*np.cos(T), 0*X, 0*X)
    n = int(round(np.log(RD)/hx)); hx = np.log(RD)/n; hth = 2*np.pi/Nth
    xi = hx*np.arange(n+1); m = n-1; N = m*Nth
    O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
    X = np.repeat(xi[1:n], Nth); T = np.tile(hth*np.arange(Nth), m)
    D = O['D'].astype(complex); G = (O["D"].T@O["D"]).tocsc().astype(complex); luG = sla.splu(G)
    Z = np.zeros(N, complex); out = {}
    for k in ks:
        t0 = time.time()
        J = Jac(Utrue, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx); Jp = Jac(Uprox, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx)
        S = sp.bmat([[J[0], J[1]], [J[2], J[3]]], format='csc').astype(complex)
        Sp = sp.bmat([[Jp[0], Jp[1]], [Jp[2], Jp[3]]], format='csc').astype(complex)
        dJ = sp.hstack([J[2] - Jp[2], J[3] - Jp[3]]).tocsr()
        lu = sla.splu(S, permc_spec='COLAMD'); lup = sla.splu(Sp, permc_spec='COLAMD')
        Mass = sp.bmat([[sp.csr_matrix((N, N)), None], [None, sp.diags(np.exp(2*X))]], format='csc').astype(complex)
        opinv = sla.LinearOperator(S.shape, matvec=lambda v: lu.solve(Mass@v), dtype=complex)
        opadj = sla.LinearOperator(S.shape, matvec=lambda v: Mass.conj().T@lu.solve(v, trans='H'), dtype=complex)
        if os.environ.get('LR_NOEIG'): ev = np.array([1e-12+0j]); V = np.zeros((S.shape[0], 1), complex); V[0, 0] = 1
        else: ev, V = sla.eigs(opinv, k=2, which='LM', tol=1e-6, maxiter=2000)
        i1 = int(np.argmax(abs(ev))); e1 = ev[i1]; lam = [1j*k*Om - 1/e for e in ev]; dist = abs(1/e1)       # pencil singularity mu: (A0 + mu Mass)x = 0, growth e^{-mu t}
        x = V[:, i1]
        if not os.environ.get('LR_DEFL'): w = x.copy()
        else: ea, W = sla.eigs(opadj, k=1, sigma=None, which='LM', tol=1e-6, maxiter=2000); w = W[:, 0]
        wx_ = np.vdot(w, x)
        P = lambda s_: s_ - x*(np.vdot(w, s_)/wx_)                   # spectral projector complement (Riesz, 1 mode)
        PH = lambda s_: s_ - w*(np.vdot(x, s_)/np.conj(wx_))
        res = {}
        for tag, PP, PPH in (('raw', lambda s_: s_, lambda s_: s_),) + ((('defl', P, PH),) if os.environ.get('LR_DEFL') else ()):
            mv = lambda y: D@PP(lu.solve(np.r_[Z, D.T@y]))[:N]
            rmv = lambda v: D.conj()@lu.solve(PPH(np.r_[D.T@v, Z]), trans='H')[N:]
            rt = lanczos(mv, rmv, D.shape[0])
            def mM(y):
                b = D.T@y; s_ = PP(lu.solve(np.r_[Z, b])); return D@luG.solve(b - dJ@s_)
            def rM(v):
                g = luG.solve(D.T@v); s_ = lu.solve(PPH(dJ.conj().T@g), trans='H'); return D.conj()@(g - s_[N:])
            res[tag] = (rt, lanczos(mM, rM, D.shape[0]))
        mvp = lambda y: D@lup.solve(np.r_[Z, D.T@y])[:N]
        rmvp = lambda v: D.conj()@lup.solve(np.r_[D.T@v, Z], trans='H')[N:]
        rp = lanczos(mvp, rmvp, D.shape[0])
        rt, Mn = res['raw']; rtd, Mnd = res.get('defl', (float('nan'), float('nan')))
        out[k] = dict(rho_true=rt, rho_prox=rp, kappa_C=rt/rp, M_near=Mn, rho_defl=rtd, M_near_defl=Mnd, dist=dist,
                      eigs=[[l.real, l.imag] for l in lam])
        print(f"R_D={RD:g} hx={hx:.4f} Nth={Nth} N={N} k={k:2d}: ||C_true||={rt:9.4g} ||C_prox||={rp:9.4g} kappa_C={rt/rp:8.3g} "
              f"M_near={Mn:9.4g} | 1-mode deflated: ||C||={rtd:9.4g} M_near={Mnd:9.4g} | nearest eig dist={dist:.4f} eigs={[f'{l.real:+.4f}{l.imag:+.4f}i' for l in lam]} [{time.time()-t0:.0f}s]", flush=True)
    return out

if __name__ == '__main__':
    a = sys.argv[1:]; RD = float(a[0]); hx = float(a[1]); Nth = int(a[2]); ks = [int(v) for v in a[3:]]
    res = run(RD, hx, Nth, ks)
    fn = os.path.join(HERE, f"lr_near_R{RD:g}_h{hx:g}_N{Nth}.json")
    json.dump({str(k): v for k, v in res.items()}, open(fn, 'w'), indent=1)

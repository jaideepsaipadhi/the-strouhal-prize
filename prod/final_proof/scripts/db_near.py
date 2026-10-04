"""db_near.py -- 135: base-flow factor kappa_k = ||C_true||/||C_prox|| with the REAL orbit's time-mean flow
(db_meanflow.py output) instead of 115's steady proxy (ke_base65.npz).  Same discretisation / norms as lr_near.py
(psi-omega log-polar FD on 1<=r<=R_D, Thom walls, Dirichlet at R_D; data f = curl^perp chi in L2_sigma, velocity L2).
Per k: raw per-harmonic inverse about the mean flow, AND (k=1) the Omega-BORDERED inverse
    [[S, b],[c^H, 0]],  b = d(residual_k=1)/dOmega = i e^{2x} OMEGA1 (orbit's k=1 vorticity),  c = orbit's k=1 psi,
i.e. the time-translation direction removed exactly as in the bordered (Omega, phase) NK inverse.  Omega = orbit's.
IND: per-harmonic about the MEAN (no harmonic coupling through the orbit's k!=0 components).
usage: python3 db_near.py R_D hx Nth k1 k2 ...   (needs db_orbit_R{R_D}_h{hx}_N{Nth}.npz)"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import lr_near
from ke_resolvent import ops, thom, fields, interp
nu = 2/65

def run(RD, hx0, Nth, ks):
    zf = [f for f in os.listdir(HERE) if f.startswith(f'db_orbit_R{RD:g}_') and f.endswith(f'_N{Nth}.npz')]
    z = np.load(os.path.join(HERE, sorted(zf)[0])); Om = float(z['Om']); lr_near.Om = Om
    xi0, th0 = z['xi'], z['th']; F = fields(xi0, th0, z['PS0'], z['OM0'])
    def Umean(X, T):
        return tuple(interp(xi0, th0, F[q], np.minimum(X, xi0[-1]), T) for q in ('px', 'pt', 'wx', 'wt'))
    def Uprox(X, T):
        r = np.exp(X); return (r*np.sin(T), r*np.cos(T), 0*X, 0*X)
    n = int(round(np.log(RD)/hx0)); hx = np.log(RD)/n; hth = 2*np.pi/Nth
    xi = hx*np.arange(n+1); m = n-1; N = m*Nth
    assert len(xi0) == n+1 and np.allclose(xi0, xi)
    O = ops(n, Nth, hx, hth); Bx, Bxx = thom(n, Nth, hx, xi)
    X = np.repeat(xi[1:n], Nth); T = np.tile(hth*np.arange(Nth), m)
    D = O['D'].astype(complex); Z = np.zeros(N, complex)
    ps1 = z['PS1'][1:n].ravel(); om1 = z['OM1'][1:n].ravel()
    out = {}
    for k in ks:
        t0 = time.time()
        J = lr_near.Jac(Umean, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx)
        Jp = lr_near.Jac(Uprox, k, n, Nth, hx, hth, xi, X, T, O, Bx, Bxx)
        S = sp.bmat([[J[0], J[1]], [J[2], J[3]]], format='csc').astype(complex)
        Sp = sp.bmat([[Jp[0], Jp[1]], [Jp[2], Jp[3]]], format='csc').astype(complex)
        def norm_of(A, nb=0):
            lu = sla.splu(A.tocsc(), permc_spec='COLAMD'); pad = np.zeros(nb, complex)
            mv = lambda y: D@lu.solve(np.r_[Z, D.T@y, pad])[:N]
            rmv = lambda v: D.conj()@lu.solve(np.r_[D.T@v, Z, pad], trans='H')[N:2*N]
            return lr_near.lanczos(mv, rmv, D.shape[0]), lu
        rt, lu = norm_of(S); rp, _ = norm_of(Sp)
        Mass = sp.bmat([[sp.csr_matrix((N, N)), None], [None, sp.diags(np.exp(2*X))]], format='csc').astype(complex)
        opinv = sla.LinearOperator(S.shape, matvec=lambda v: lu.solve(Mass@v), dtype=complex)
        try:
            ev = sla.eigs(opinv, k=2, which='LM', tol=1e-6, maxiter=3000, return_eigenvectors=False)
            lam = [1j*k*Om - 1/e for e in ev]; dist = float(min(abs(1/ev)))
        except Exception as e:
            lam = []; dist = float('nan')
        rec = dict(Om=Om, rho_true=rt, rho_prox=rp, kappa=rt/rp, dist=dist, eigs=[[l.real, l.imag] for l in lam])
        if k == 1:
            b = np.r_[Z, 1j*np.exp(2*X)*om1]; cvec = np.r_[ps1, Z]
            b /= np.linalg.norm(b); cvec /= np.linalg.norm(cvec)
            Sb = sp.bmat([[S, sp.csc_matrix(b[:, None])], [sp.csc_matrix(cvec.conj()[None, :]), None]], format='csc')
            rb, _ = norm_of(Sb, 1); rec.update(rho_border=rb, kappa_border=rb/rp)
        out[k] = rec
        print(f"R_D={RD:g} hx={hx:.4f} Nth={Nth} N={N} k={k:2d} Om={Om:.5f}: ||C_mean||={rt:9.4g} ||C_prox||={rp:9.4g} "
              f"kappa={rt/rp:8.3g}" + (f" | bordered ||C||={rec['rho_border']:9.4g} kappa_b={rec['kappa_border']:7.3g}" if k == 1 else "")
              + f" | nearest eig dist={dist:.4f} eigs={[f'{l.real:+.4f}{l.imag:+.4f}i' for l in lam]} [{time.time()-t0:.0f}s]", flush=True)
    return out

if __name__ == '__main__':
    a = sys.argv[1:]; RD = float(a[0]); hx = float(a[1]); Nth = int(a[2]); ks = [int(v) for v in a[3:]]
    res = run(RD, hx, Nth, ks)
    json.dump({str(k): v for k, v in res.items()}, open(os.path.join(HERE, f"db_near_R{RD:g}_h{hx:g}_N{Nth}_k{'_'.join(map(str, ks))}.json"), 'w'), indent=1)

# en_norm: operator norm of the wake-edge reflection  rho_R : data -> d|_{S1}, relative to u_true|_{S1}, over ALL
# force data supported in r <= rdata (grid-resolved nodal forces, both directions, both y-parities).  IND (float).
#   rho_R^op := sup_f ||(u_hyb - u_true)(f)||_{H1(S1)} / ||u_true(f)||_{H1(S1)}   (generalized singular value)
# usage: python3 en_norm.py K [json opts]   K = harmonic k (uncoupled) ; opts: R2, rdata, smin, J (coupled list), data_blocks,
#        rings, frac, h0, box, eps, check(134 Gaussian sanity)
import numpy as np, scipy.sparse as sp, sys, json, time
from en_ops import Setup, lu, gsvd_max
def main(k, o):
    t0 = time.time()
    J = o.get('J'); S = Setup(k, R2=o.get('R2', 100.0), J=J, frac=o.get('frac', 0.1), h0=o.get('h0', 0.4),
                              box=tuple(o.get('box', (2, 3, 2))), eps=o.get('eps', 1.0))
    N, nb = S.N, len(S.J); kpos = S.J.index(k)
    rings = o.get('rings', {'S1': [37, 50], 'S1in': [15, 20], 'edge': [90, 100]})
    G = {n: S.ring_op(a, b) for n, (a, b) in rings.items()}
    nodes = S.data_nodes(o.get('rdata', 37.0), o.get('smin', 1.0))
    Bf = S.rhs_basis(nodes); nd = Bf.shape[1]
    dblocks = o.get('data_blocks', 'k')     # 'k' = data only in harmonic k ; 'all' = data in every block
    dbl = [kpos] if dblocks == 'k' else list(range(nb))
    res = {'k': k, 'J': S.J, 'nx': S.nx, 'ny': S.ny, 'ndata_nodes': int(len(nodes)), 'data_blocks': dblocks,
           'eps': S.eps, 'alpha': (None if nb == 1 else [S.alpha.real, S.alpha.imag])}
    out = {}
    for par in (-1, 1):
        E, R = S.fold(par)
        # full rhs: stack of basis for each data block, zero on boundary rows
        cols = []
        interior = sp.diags((~S.bnd).astype(float))
        for b in dbl:
            blk = [sp.csc_matrix((2*N, nd))]*nb
            blk = [sp.csc_matrix((N, nd)) if False else None for _ in range(nb)]
            parts = []
            for a in range(nb):
                parts += [sp.csc_matrix((N, nd)), (interior @ Bf) if a == b else sp.csc_matrix((N, nd))]
            cols.append(sp.vstack(parts, format='csc'))
        Bfull = sp.hstack(cols, format='csc')
        # parity projection (fold restriction picks own rows; symmetric extension handled by E): project data first
        mir = S.ix*S.ny + (S.ny - 1 - S.jy)
        Pm = sp.csr_matrix((np.ones(N), (np.arange(N), mir)), shape=(N, N))
        Pfull = []
        for a, j in enumerate(S.J):
            p = par*(-1)**(j - S.J[0]); Pb = (sp.identity(N) + p*Pm)/2; Pfull += [Pb, Pb]
        Bsym = sp.block_diag(Pfull, format='csr') @ Bfull
        Bh = (R @ Bsym).toarray().astype(complex)
        sols = {}
        for tag in ('true', 'hyb'):
            ts = time.time(); A = S.build(tag); Ah = (R @ A @ E).tocsc(); F = lu(Ah)
            X = np.empty_like(Bh)
            for c0 in range(0, Bh.shape[1], 200): X[:, c0:c0+200] = F.solve(Bh[:, c0:c0+200])
            rr = np.linalg.norm(Ah @ X[:, :5] - Bh[:, :5])/np.linalg.norm(Bh[:, :5])
            # ring images, psi part of every harmonic block
            Xf = E @ X
            sols[tag] = {n: np.vstack([g @ Xf[2*a*N:(2*a+1)*N] for a in range(nb)]) for n, g in G.items()}
            sols[tag + '_kblk'] = {n: g @ Xf[2*kpos*N:(2*kpos+1)*N] for n, g in G.items()}
            res.setdefault('lu', []).append([tag, par, round(time.time()-ts, 1), float(rr), int(Ah.shape[0])])
            del F
        for n in rings:
            for scope, key in (('all', ''), ('kblk', '_kblk')):
                if nb == 1 and scope == 'kblk': continue
                At = sols['true' + key][n]; Ad = sols['hyb' + key][n] - At
                g, s = gsvd_max(At, Ad)
                out['%s_%s_par%+d' % (n, scope, par)] = {'%.0e' % t: v for t, v in g.items()}
                # fraction of data directions visible on the ring
                out['%s_%s_par%+d' % (n, scope, par)]['svals_T'] = [float(s[0]), float(s[min(len(s)-1, 20)]), float(s[-1])]
        if o.get('check') and nb == 1:   # 134 sanity: unit Gaussian force at origin (fx for par=-1, fy for par=+1)
            sig = 1.0; gg = np.exp(-(S.X**2 + S.Y**2)/sig**2)/(np.pi*sig**2)
            rhs = -(-2*S.Y/sig**2)*gg if par < 0 else (-2*S.X/sig**2)*gg
            b = np.concatenate([np.zeros(N), np.where(S.bnd, 0, rhs)]).astype(complex)
            xs = {}
            for tag in ('true', 'hyb'):
                A = S.build(tag); Ah = (R @ A @ E).tocsc(); F = lu(Ah); xs[tag] = E @ F.solve(R @ b); del F
            for n, g in G.items():
                out['check134_%s_par%+d' % (n, par)] = float(np.linalg.norm(g @ (xs['hyb'][:N] - xs['true'][:N]))/np.linalg.norm(g @ xs['true'][:N]))
    res['out'] = out; res['sec'] = round(time.time()-t0, 1)
    print(json.dumps(res), flush=True); return res
if __name__ == '__main__':
    k = int(sys.argv[1]); o = json.loads(sys.argv[2]) if len(sys.argv) > 2 else {}
    main(k, o)

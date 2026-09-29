"""build_Jr_Br(f): the bordered, symmetry-reduced real pencil (Jr, Br) for a loaded steady state.

Factored verbatim out of run_hopf.py so it can be called once per Re by track_hopf.py. run_hopf.py is
left untouched and still works standalone; this module is the single definition both now share.
"""
import numpy as np, scipy.sparse as sp, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid, WA
from block import poisson_block
from d0full2 import assemble_D0
from symmetry import embed, project
import oseen_rows

def build_Jr_Br(f, verbose=False, lam_e=0.0):
    """lam_e: the temporal eigenvalue the OUTER CONDITION is built for. 0 (default) reproduces the old
    steady-DtN pencil exactly. Nonzero makes the omega DtN carry the outgoing wave e^{-lam_e r}, which is
    what the harmonic far field actually is -- see omdtn_e.py. Because lam_e is then BOTH an input to the
    operator and the output of the eigensolve, the Stage B problem becomes a NONLINEAR eigenproblem,
    solved by the fixed point in run_hopf_e.py."""
    Rn=float(f['Rn']); E=int(f['E']); J=int(f['J']); M=int(f['M']); Re=float(f['Re']); nu=2.0/Re
    # same two gates run_hopf applies: never build a pencil on an unconverged or wrong-map base state
    if 'resid' in f.files and float(f['resid']) > float(os.environ.get('FTOL','1e-8')):
        raise SystemExit('base state NOT converged: |F| = %.3e' % float(f['resid']))
    if 'a' in f.files and abs(float(f['a'])-WA) > 1e-12:
        raise SystemExit('wake-map mismatch: file a=%g, run WMAP=%g' % (float(f['a']), WA))
    g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
    PSI0, OM0 = f['psi'], f['om']
    L, pde, G3 = poisson_block(g, M)
    e2 = np.exp(2*g.xi); pm = np.repeat(pde.astype(float), nm)
    S_ = sp.block_diag([e2[i]*G3 for i in range(NR)]).tocsr()
    B = sp.bmat([[sp.csr_matrix((n,n)), sp.csr_matrix((n,n))],
                 [sp.csr_matrix((n,n)), sp.diags(pm) @ S_]]).tocsc()
    Jm = assemble_D0(g, M, PSI0, OM0, 0, 0.0, nu, W=min(16,M))
    OS = oseen_rows.build(g, M, nu, lam_e)           # OSEEN outer rows, not free-stream Dirichlet
    Jm = oseen_rows.patch_block(Jm, g, M, OS).tocsc()
    Se, nr1 = embed(1, M, NR); Pe, _ = project(1, M, NR)
    S2 = sp.block_diag([Se, Se]).tocsr(); P2 = sp.block_diag([Pe, Pe]).tocsr()
    Jr = (P2 @ Jm @ S2).tocsc(); Br = (P2 @ B @ S2).tocsc()
    # the drag column does NOT project out of the k=1 sector (measured), so the eigenproblem is bordered
    _, _, _colD, _rowD, _ = oseen_rows.rows_and_borders(g, M, OS)
    _cr = (P2 @ _colD).reshape(-1, 1); _rr = (_rowD @ S2).reshape(1, -1)
    Jr = sp.bmat([[Jr, sp.csr_matrix(_cr)],
                  [sp.csr_matrix(_rr), sp.csr_matrix(np.array([[1.0 + 0j]]))]]).tocsc()
    Br = sp.bmat([[Br, sp.csr_matrix((Br.shape[0], 1))],
                  [sp.csr_matrix((1, Br.shape[1])), sp.csr_matrix((1, 1))]]).tocsc()
    if verbose:
        print('  Re=%g  reduced dim %d (full %d)' % (Re, Jr.shape[0], Jm.shape[0]), flush=True)
    return Jr, Br

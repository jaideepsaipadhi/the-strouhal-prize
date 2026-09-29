"""Persistent per-harmonic LU workers. SuperLU objects cannot be pickled, so instead of shipping factorisations
back to the parent we keep each harmonic in its own long-lived process and talk to it over a Pipe:
    ('fac', PSI0, OM0, Om) -> factor this harmonic's D0 (equilibrated), reply 'ok'
    ('solve', b)           -> reply with c * U^{-1} L^{-1} (r * b)
    ('stop',)              -> exit
This keeps the K+1 factorisations genuinely parallel while the solves stay usable from the parent.
"""
import numpy as np, scipy.sparse.linalg as spla, os, sys
from multiprocessing import Process, Pipe

def _worker(conn, k, gargs, nu, Wb):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from grid import Grid; from d0full2 import assemble_D0; from equil import ruiz
    from symmetry import embed, project
    import scipy.sparse as sp
    import oseen_rows
    Rn,E,J,M,a = gargs
    g = Grid(Rn=Rn,E=E,J=J,Nphi=4*M+2,a=a); NR=g.NR
    S_,_ = embed(k,M,NR); P_,_ = project(k,M,NR)
    EM = sp.block_diag([S_,S_]).tocsr(); PR = sp.block_diag([P_,P_]).tocsr()
    OS = oseen_rows.build(g, M, nu)
    # The Jacobian's outer rows are the Oseen DtN + (W.3) gate (oseen_rows.apply_outer_k_lin). If the
    # preconditioner keeps assemble_D0's own outer rows the two operators differ on EVERY outer node --
    # a rank-2*nm mismatch that leaves the block-Jacobi preconditioner useless and GMRES stalling. It is
    # the same class of bug as adv_fast's h-range: a silent disagreement between residual and Jacobian.
    # The linearised outer rows are k-INDEPENDENT (verified: the k-dependence of apply_outer_k lives
    # entirely in the free-stream DATA and the drag SOURCE, neither of which is part of the linear block);
    # the drag border, by contrast, is k=0 only.
    _, _, colD, rowD, _ = oseen_rows.rows_and_borders(g, M, OS)
    lu=None; r_=None; c_=None; NB=0
    while True:
        msg = conn.recv()
        if msg[0]=='stop': break
        if msg[0]=='fac':
            _,PSI0,OM0,Om = msg
            D = assemble_D0(g,M,PSI0,OM0,k,Om,nu,W=Wb)
            D = oseen_rows.patch_block(D, g, M, OS)
            Dr = (PR @ D @ EM).tocsc()
            if k == 0:                      # the drag unknown lives in the k=0 block (Stokes-paradox kernel)
                cr = (PR @ colD).reshape(-1,1); rr = (rowD @ EM).reshape(1,-1)
                Dr = sp.bmat([[Dr, sp.csr_matrix(cr)],
                              [sp.csr_matrix(rr), sp.csr_matrix(np.array([[1.0+0j]]))]]).tocsc()
                NB = 1
            Ae,r_,c_ = ruiz(Dr); lu = spla.splu(Ae.tocsc())
            conn.send(('ok', Dr.shape[0]-NB, int(Dr.nnz), int(lu.L.nnz+lu.U.nnz)))
        elif msg[0]=='mat':
            conn.send(('m', Dr))
        elif msg[0]=='solve':
            b = msg[1]
            if NB: b = np.concatenate([b, np.zeros(NB, complex)])
            x = c_*lu.solve(r_*b)
            conn.send(('x', x[:len(x)-NB] if NB else x))

class LUFarm:
    def __init__(self, ks, gargs, nu, Wb):
        self.Wb=Wb
        self.ks=list(ks); self.pipes={}; self.procs={}
        for k in self.ks:
            par,ch = Pipe()
            p = Process(target=_worker, args=(ch,k,gargs,nu,Wb), daemon=True); p.start()
            self.pipes[k]=par; self.procs[k]=p
    def factor(self, PSI0, OM0, Om):
        for k in self.ks: self.pipes[k].send(('fac',PSI0,OM0,Om))
        self.info = [self.pipes[k].recv() for k in self.ks]
        return [t[1] for t in self.info]
    def mat(self, k):
        self.pipes[k].send(('mat',)); return self.pipes[k].recv()[1]
    def solve_one(self, k, b):
        self.pipes[k].send(('solve', b)); return self.pipes[k].recv()[1]
    def solve(self, blocks):
        for k in self.ks: self.pipes[k].send(('solve', blocks[k]))
        return {k: self.pipes[k].recv()[1] for k in self.ks}
    def stop(self):
        for k in self.ks:
            try: self.pipes[k].send(('stop',))
            except Exception: pass

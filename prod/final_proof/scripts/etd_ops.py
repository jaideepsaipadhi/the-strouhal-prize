# 152: block-tridiagonal-in-k exterior reference (vortex-street harmonic U_1 put INTO the reference).  float, IND.
#   chain k in ks (contiguous), common MAC window grid (wknp_ops.Grid), u = 0 on the box, pressure per block.
#   Reference (row k):  L_k u_k + C+ u_{k-1} + C- u_{k+1},   L_k = ikOm + ubar1 d1 - nu Lap + grad p, div u_k = 0
#     mode 'T' (task):  C+ = (w_1.grad),  C- = (w_{-1}.grad)          [transport part of the U_1 coupling]
#     mode 'F' (full):  C+ = B_{w_1} = (w_1.grad) + (.).grad w_1, ...   [whole U_1 coupling]
#   Remainder R (maps chain + virtual out-of-chain source blocks -> chain rows):
#     B0 = ubar2 d2 + (.).grad ubar (diag);  mode T: N_{+-1} = (.).grad w_{+-1};  j=+-2 full B_{w_{+-2}};
#     cut couplings: k_min <- k_min-1 (incl. k=0), k_max <- k_max+1 (all of B_{w_{+-1}} there), +-2 cuts, k=1 <- k=-1 via w_2.
#     mode 'D' (check): C = 0 (decoupled, = 132's per-k ref B on this grid); all U_{+-1} in R.
#   The chain inverse = block LU = the exact matrix continued fraction
#     Sig_{kmax} = L_{kmax},  Sig_k = L_k - C-_k Sig_{k+1}^{-1} C+_{k+1};  (verified against the direct solve in etd_cf.py)
import sys, os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import wknp_ops as wo, ek1_ops as eo, ek1_field as ef
nu, Om = ef.nu, ef.Om

def dg(v): return sp.diags(np.ravel(v))

def build_T(g, j, conj=False):
    (ua, da), (ub, db) = eo.fields_on(g, j); f = np.conj if conj else (lambda z: z)
    B11 = dg(f(ua[0]))@g.D1_1+dg(f(ua[1]))@g.D2_1; B22 = dg(f(ub[0]))@g.D1_2+dg(f(ub[1]))@g.D2_2
    return sp.block_diag([B11, B22], format='csr')

def build_N(g, j, conj=False):
    (ua, da), (ub, db) = eo.fields_on(g, j); f = np.conj if conj else (lambda z: z)
    B11 = dg(f(da[0][0])); B12 = dg(f(da[0][1]))@g.I21; B21 = dg(f(db[1][0]))@g.I12; B22 = dg(f(db[1][1]))
    return sp.bmat([[B11, B12], [B21, B22]], format='csr')

class Chain:
    def __init__(s, g, ks, mode='T'):
        s.g, s.ks, s.mode = g, list(ks), mode
        n = g.n1+g.n2; s.n = n; s.Nb = n+g.np_; nb = len(ks)
        blocks = [[None]*nb for _ in range(nb)]; s.B0 = {}
        for i, k in enumerate(ks):
            Sad, B0 = eo.build_real(g, k, 'B'); blocks[i][i] = Sad.tocsr(); s.B0[k] = B0
        T1, T1c = build_T(g, 1), build_T(g, 1, True)
        N1, N1c = build_N(g, 1), build_N(g, 1, True)
        z = 0*T1
        s.C = {'T': {+1: T1, -1: T1c}, 'F': {+1: T1+N1, -1: T1c+N1c}, 'D': {+1: z, -1: z}}[mode]   # C[+1]: from k-1, C[-1]: from k+1
        s.N = {+1: N1, -1: N1c}; s.F = {+1: T1+N1, -1: T1c+N1c}
        s.F2 = {+2: eo.build_Bj(g, 2), -2: eo.build_Bj(g, 2, conj=True)}
        Z = sp.csr_matrix((g.np_, n)); Zc = sp.csr_matrix((s.Nb, g.np_))
        pad = lambda M: sp.bmat([[M, sp.csr_matrix((n, g.np_))], [Z, sp.csr_matrix((g.np_, g.np_))]], format='csr')
        for i in range(nb):
            if i > 0: blocks[i][i-1] = pad(s.C[+1])
            if i < nb-1: blocks[i][i+1] = pad(s.C[-1])
        s.G = sp.bmat(blocks, format='csc')
        s.lu = sla.splu(s.G, permc_spec='MMD_AT_PLUS_A', options=dict(SymmetricMode=True))

    def rem(s):
        """remainder as list of (target block index, source label, source k, sparse n x n operator, tag)."""
        ks, out = s.ks, []
        kmin, kmax = ks[0], ks[-1]
        for i, k in enumerate(ks):
            out.append((i, k, s.B0[k], 'B0'))
            for sgn in (+1, -1):                     # U_{+-1}: source k-sgn
                src = k-sgn
                if kmin <= src <= kmax:
                    if s.mode == 'T': out.append((i, src, s.N[sgn], 'N1'))
                    if s.mode == 'D': out.append((i, src, s.F[sgn], 'F1'))
                else:
                    out.append((i, src, s.F[sgn], 'cut1'))
            for sgn in (+2, -2):
                src = k-sgn
                out.append((i, src, s.F2[sgn], 'j2' if kmin <= src <= kmax else 'cut2'))
            # (k=1, sgn=+2 gives src=-1: the u_{-1}=conj(u_1) input via w_2; its row mass is that of a source block)
        return out

    def rows(s, tglob, batch=160):
        """rows of the velocity part of G^{-1} at global target dofs: yields (t, R) with R[:, b*Nb:(b)*Nb+n] per block."""
        N = s.G.shape[0]
        for a in range(0, len(tglob), batch):
            t = tglob[a:a+batch]; E = np.zeros((N, len(t)), complex); E[t, np.arange(len(t))] = 1.0
            yield t, s.lu.solve(E, 'T').T

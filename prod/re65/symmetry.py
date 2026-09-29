"""The spatio-temporal symmetry  f(r, -theta, tau+pi) = -f(r, theta, tau)  <=>  c_{k,-m} = (-1)^{k+1} c_{k,m}.
Compatible with the wake map because theta(phi) = phi - a sin(phi) is ODD.
Imposing it halves the angular unknowns (the biggest single LU saving: ~4x).
"""
import numpy as np

def sym_project(C, k):
    """Project (NR, 2M+1) coefficients onto the symmetric subspace for harmonic k."""
    s = (-1.0)**(k+1)
    return (C + s*C[:, ::-1])/2

def sym_defect(C, k):
    s = (-1.0)**(k+1)
    return np.abs(C - s*C[:, ::-1]).max()/max(1e-300, np.abs(C).max())

import scipy.sparse as sp

def indep_modes(k, M):
    """Independent angular modes for harmonic k under c_{-m} = s c_m, s = (-1)^{k+1}.
    s = +1 (k odd): m = 0..M free.   s = -1 (k even): c_0 = -c_0 => c_0 = 0, so m = 1..M."""
    s = (-1)**(k+1)
    return (list(range(0, M+1)) if s == 1 else list(range(1, M+1))), s

def embed(k, M, NR):
    """Sparse (NR*(2M+1)) x (NR*n_red) embedding of the reduced representation into the full one."""
    ms, s = indep_modes(k, M); nm = 2*M+1; nr_ = len(ms)
    R=[];C=[];V=[]
    for i in range(NR):
        for a, m in enumerate(ms):
            R.append(i*nm + (m+M)); C.append(i*nr_ + a); V.append(1.0)
            if m != 0:
                R.append(i*nm + (-m+M)); C.append(i*nr_ + a); V.append(float(s))
    return sp.coo_matrix((V,(R,C)), shape=(NR*nm, NR*nr_)).tocsr(), nr_

def project(k, M, NR):
    """Sparse (NR*n_red) x (NR*(2M+1)) selection of the independent modes."""
    ms, s = indep_modes(k, M); nm = 2*M+1; nr_ = len(ms)
    R=[];C=[];V=[]
    for i in range(NR):
        for a, m in enumerate(ms):
            R.append(i*nr_ + a); C.append(i*nm + (m+M)); V.append(1.0)
    return sp.coo_matrix((V,(R,C)), shape=(NR*nr_, NR*nm)).tocsr(), nr_

def reduce_block(A, k, M, NR):
    """Reduce a full [psi; om] block to the symmetric subspace: A_red = blkdiag(P,P) A blkdiag(S,S)."""
    S, nr_ = embed(k, M, NR); P, _ = project(k, M, NR)
    S2 = sp.block_diag([S, S]).tocsr(); P2 = sp.block_diag([P, P]).tocsr()
    return (P2 @ A @ S2).tocsc(), nr_

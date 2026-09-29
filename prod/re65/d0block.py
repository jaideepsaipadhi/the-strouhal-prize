"""Per-harmonic mean-flow block D0(k) for the L2'' preconditioner.
Linearised advection about the mean flow (psibar, ombar), in the scaled formulation:
    A[dpsi,dom] = g'^2 ( psibar_xi dom_phi - psibar_phi dom_xi + dpsi_xi ombar_phi - dpsi_phi ombar_xi )
For each radial node i, multiplication by a phi-function is BANDED in Fourier (bandwidth = the coefficient's
truncated angular bandwidth W), so D0 is sparse. Radial coupling enters only through the element D_xi matrices.
D0 is a PRECONDITIONER, so truncating the coefficients' angular spectrum at W is harmless -- any error is absorbed
into the measured Z1.
"""
import numpy as np, scipy.sparse as sp, sys
sys.path.insert(0,'/root/cyl/prod'); from angular import ang_laplace

def mult_banded(c_phys, M, W, Npad):
    """Fourier matrix of multiplication by the real function c (given on the padded phi grid), truncated to |h|<=W."""
    C = np.fft.fft(c_phys)/Npad
    coef = {h: C[h % Npad] for h in range(-W, W+1)}
    n = 2*M+1
    rows, cols, vals = [], [], []
    for h, c in coef.items():
        if abs(c) == 0: continue
        for j, m in enumerate(range(-M, M+1)):
            mm = m + h
            if -M <= mm <= M: rows.append(mm+M); cols.append(j); vals.append(c)
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n), dtype=complex)

def d0_advection(g, M, PSIb, OMb, W=16):
    """Sparse (2*NR*nm) x (2*NR*nm) advection block [rows: om-eq] x [cols: (dpsi, dom)] for the k-independent part."""
    nm = 2*M+1; NR = g.NR; J1 = g.J+1
    Npad = 4*M+2; phi = 2*np.pi*np.arange(Npad)/Npad; gp2 = (1-g.a*np.cos(phi))**2
    mvec = np.arange(-M, M+1)
    def tophys(C):
        F = np.zeros((NR, Npad), dtype=complex)
        for j, m in enumerate(mvec): F[:, m % Npad] = C[:, j]
        return np.real(np.fft.ifft(F, axis=1)*Npad)
    ps_xi, ps_phi = tophys(g.dxi(PSIb)), tophys(PSIb*(1j*mvec)[None, :])
    om_xi, om_phi = tophys(g.dxi(OMb)), tophys(OMb*(1j*mvec)[None, :])
    Dphi = sp.diags(1j*mvec)
    blocks_pp = {}; blocks_po = {}
    for i in range(NR):
        Mpx = mult_banded(gp2*ps_xi[i], M, W, Npad)      # multiplies dom_phi
        Mpp = mult_banded(gp2*ps_phi[i], M, W, Npad)     # multiplies dom_xi
        Mox = mult_banded(gp2*om_xi[i], M, W, Npad)      # multiplies dpsi_phi   (with minus)
        Mop = mult_banded(gp2*om_phi[i], M, W, Npad)     # multiplies dpsi_xi
        blocks_pp[i] = (Mpx @ Dphi, Mpp, Mop, Mox @ Dphi)
    # assemble
    rows = []
    for i in range(NR):
        e = i // J1; loc = i % J1; D = g.Dxi[e]; base = e*J1
        Mpx_D, Mpp, Mop, Mox_D = blocks_pp[i]
        rowblocks_psi = {}; rowblocks_om = {}
        rowblocks_om[i] = Mpx_D                                   # psibar_xi dom_phi
        for j in range(J1):                                       # -psibar_phi dom_xi
            rowblocks_om[base+j] = rowblocks_om.get(base+j, 0) - D[loc, j]*Mpp
        rowblocks_psi[i] = -Mox_D                                 # -dpsi_phi ombar_xi
        for j in range(J1):                                       # +dpsi_xi ombar_phi
            rowblocks_psi[base+j] = rowblocks_psi.get(base+j, 0) + D[loc, j]*Mop
        rows.append((rowblocks_psi, rowblocks_om))
    return rows

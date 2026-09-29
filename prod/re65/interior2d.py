"""THE 2-D INTERIOR BLOCK: annulus 1 <= r <= Rn, cylinder EXACT, linearised NS in psi-omega,
Fourier in theta (MODE-COUPLED through the variable base flow), finite difference in r.

WHY POLAR AND NOT THE RECTANGLE. The rectangle was chosen in Piece 2 to avoid the corner and the
e^{2 lam R_n} conjugation IN THE EXTERIOR DtN. For the INTERIOR block the requirement is different: the
cylinder must be a coordinate line so no-slip (psi = 0 AND d_n psi = 0) is imposed exactly and 2nd order
is not lost to an immersed boundary. In polar the cylinder is r = 1 exactly. The outer condition here is
a well-posed surrogate, not the exterior DtN -- see SCOPE.

EQUATIONS (u = grad^perp psi, so u_r = (1/r) d_th psi, u_th = -d_r psi):

    Delta psi + om = 0
    nu Delta om - (U_r d_r + (U_th/r) d_th) om - (u_r d_r Om_0 + (u_th/r) d_th Om_0) - lam_e om = f

The THIRD term is the mode coupling: Om_0 depends on theta, so it mixes Fourier modes. That is exactly
what the parallel-flow model (interior.py) could not represent, and it is why the coupling criterion
cannot be checked mode by mode in sup norm.

BOUNDARY CONDITIONS
  r = 1  : psi = 0 (Dirichlet) and d_r psi = 0. The second is NOT a condition on psi in the Poisson
           solve -- it is what DETERMINES the wall vorticity. Implemented as: the row at the wall for
           the OM unknown is  d_r psi = 0  (a constraint coupling om to psi), which is the linear form
           of Thom's formula and keeps the operator square.
  r = Rn : psi DtN d_r psi = -(|m|/Rn) psi (EXACT -- psi is harmonic outside, no expansion);
           om Robin  d_r om = -q_m om  with q_m the harmonic decay rate (surrogate, see SCOPE).

SCOPE, STATED BEFORE ANY NUMBER. (i) The base flow is a smooth ANALYTIC SURROGATE (potential flow plus a
wake deficit, no-slip enforced), not the certified steady state -- that does not exist yet. (ii) The outer
om condition is a surrogate for the exact gam-DtN, whose natural form is the CHANNEL multiplier, not a
circle. So the number below certifies THE MACHINERY -- that ||A_om^{-1}||_inf is finite, computable and
N-STABLE on a genuinely mode-coupled 2-D block with the cylinder -- and NOT the final constant. The
sensitivity to the outer condition is reported so the reader can see how much of it is surrogate.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

def base_flow(r, th, defc=0.35, wk=0.8):
    """potential flow past the cylinder + a smooth wake deficit; no-slip at r=1 by construction."""
    c, s = np.cos(th), np.sin(th)
    Ur =  (1 - 1/r**2)*c
    Ut = -(1 + 1/r**2)*s
    # wake: deficit centred on the downstream axis, vanishing at r=1
    x1, x2 = r*c, r*s
    dw = defc*(1 - 1/r**2)*np.exp(-(x2/wk)**2)*(x1 > 0)*np.tanh(np.maximum(x1,0)/2)
    Ur = Ur - dw*c;  Ut = Ut + dw*s
    # Om_0 = curl U  (computed spectrally below from the fields, so return components only)
    return Ur, Ut

def grids(Nr, Nt, Rn):
    r = np.linspace(1.0, Rn, Nr); dr = r[1]-r[0]
    th = 2*np.pi*np.arange(Nt)/Nt; dth = th[1]-th[0]
    return r, dr, th, dth

def dth_op(F, dth):
    return (np.roll(F,-1,axis=1) - np.roll(F,1,axis=1))/(2*dth)

def assemble(Nr, Nt, Rn, nu, lam_e, outer_q=None):
    r, dr, th, dth = grids(Nr, Nt, Rn)
    R, TH = np.meshgrid(r, th, indexing='ij')
    Ur, Ut = base_flow(R, TH)
    # Om_0 = (1/r) d_r(r Ut) - (1/r) d_th Ur
    rUt = R*Ut
    drrUt = np.gradient(rUt, r, axis=0, edge_order=2)
    Om0 = (drrUt - dth_op(Ur, dth))/R
    dOm0_dr = np.gradient(Om0, r, axis=0, edge_order=2)
    dOm0_dth = dth_op(Om0, dth)
    n = Nr*Nt
    idx = lambda i,j: i*Nt + (j % Nt)
    P = lambda i,j: idx(i,j); W = lambda i,j: n + idx(i,j)
    rows, cols, vals = [], [], []
    def add(rw, cl, v):
        rows.append(rw); cols.append(cl); vals.append(v)
    if outer_q is None:
        outer_q = abs(np.sqrt(complex(lam_e)/nu)) if lam_e != 0 else 1.0
    for i in range(Nr):
        for j in range(Nt):
            ri = r[i]
            # ---------------- psi block ----------------
            if i == 0:
                add(P(i,j), P(i,j), 1.0)                                   # psi = 0 on the cylinder
            elif i == Nr-1:
                # exact Laplace DtN, spectral in theta: d_r psi + (|m|/Rn) psi = 0
                add(P(i,j), P(i,j), 3/(2*dr)); add(P(i,j), P(i-1,j), -4/(2*dr)); add(P(i,j), P(i-2,j), 1/(2*dr))
                for jj in range(Nt):     # (|m|/Rn) as a dense circulant in theta
                    c = sum(abs(m)*np.exp(2j*np.pi*m*(j-jj)/Nt) for m in range(-(Nt//2), Nt//2))/Nt/Rn
                    if abs(c) > 1e-14: add(P(i,j), P(i,jj), c)
            else:
                add(P(i,j), P(i-1,j), 1/dr**2 - 1/(2*ri*dr))
                add(P(i,j), P(i,j),  -2/dr**2 - 2/(ri**2*dth**2))
                add(P(i,j), P(i+1,j), 1/dr**2 + 1/(2*ri*dr))
                add(P(i,j), P(i,j-1), 1/(ri**2*dth**2)); add(P(i,j), P(i,j+1), 1/(ri**2*dth**2))
                add(P(i,j), W(i,j), 1.0)
            # ---------------- omega block ----------------
            if i == 0:
                # WALL VORTICITY. psi = 0 and d_r psi = 0 at r=1, and Delta psi = -om, so along the
                # wall d_th^2 psi = 0 and om_0 = -d_rr psi. Taylor-expanding psi_1 about the wall with
                # both no-slip conditions used gives THOM  om_0 = -2 psi_1/dr^2, which is only FIRST
                # order and was measured as such. WOODS carries one more term and is SECOND order:
                #     om_0 + om_1/2 + 3 psi_1/dr^2 = 0.
                add(W(i,j), W(i,j), 1.0); add(W(i,j), W(i+1,j), 0.5); add(W(i,j), P(i+1,j), 3.0/dr**2)
            elif i == Nr-1:
                add(W(i,j), W(i,j), 3/(2*dr) + outer_q); add(W(i,j), W(i-1,j), -4/(2*dr)); add(W(i,j), W(i-2,j), 1/(2*dr))
            else:
                add(W(i,j), W(i-1,j), nu*(1/dr**2 - 1/(2*ri*dr)) + Ur[i,j]/(2*dr))
                add(W(i,j), W(i,j),  nu*(-2/dr**2 - 2/(ri**2*dth**2)) - lam_e)
                add(W(i,j), W(i+1,j), nu*(1/dr**2 + 1/(2*ri*dr)) - Ur[i,j]/(2*dr))
                add(W(i,j), W(i,j-1), nu/(ri**2*dth**2) + Ut[i,j]/(ri*2*dth))
                add(W(i,j), W(i,j+1), nu/(ri**2*dth**2) - Ut[i,j]/(ri*2*dth))
                # MODE COUPLING: -(u_r d_r Om_0 + (u_th/r) d_th Om_0),  u_r=(1/r)d_th psi, u_th=-d_r psi
                a = -dOm0_dr[i,j]/ri; b = dOm0_dth[i,j]/ri
                add(W(i,j), P(i,j-1), -a/(2*dth)); add(W(i,j), P(i,j+1), a/(2*dth))
                add(W(i,j), P(i-1,j), -b/(2*dr));  add(W(i,j), P(i+1,j), b/(2*dr))
    A = sp.csr_matrix((vals, (rows, cols)), shape=(2*n, 2*n), dtype=complex)
    return A, r, th, Om0

def inf_norm_inv(A):
    """||A^{-1}||_{inf->inf} = ||A^{-T}||_1, by Hager-Higham on the LU-factored operator."""
    lu = spla.splu(A.T.tocsc())
    op = spla.LinearOperator(A.shape, matvec=lu.solve,
                             rmatvec=lambda x: spla.splu(A.tocsc()).solve(x))
    return spla.onenormest(op)

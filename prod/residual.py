"""Multi-harmonic space-time residual for the production near-zone discretisation.
State: X = (om_k, psi_k)_{k=0..K} as (NR, nm) complex arrays, plus Omega. The physical field is real, so the
k<0 harmonics are recovered as (X_{-k})_m = conj((X_k)_{-m}).
Scaled equations (multiply by g'^3 e^{2 xi}):
    psi : L psi_k + [G3 e^{2xi}] om_k = 0
    om  : nu L om_k - i k Omega [G3 e^{2xi}] om_k - N_k = 0,   N_k = sum_{k'} adv(psi_{k'}, om_{k-k'})
Row replacement (see NOTES.md): wall psi-row -> psi_k = 0 ; wall om-row -> d_xi psi_k = 0 ;
outer rows -> Dirichlet data; element interfaces -> C^0 / C^1 matching for each field.
"""
import numpy as np, scipy.sparse as sp, sys
sys.path.insert(0,'/root/cyl/prod'); from advect import adv

def conj_harm(C):
    """(X_{-k})_m = conj((X_k)_{-m})"""
    return np.conj(C[:, ::-1])

def nonlin(g, M, PSI, OM, K):
    """N_k for k = 0..K by pseudo-spectral sampling in tau (NT = 4K+4 samples, exact for a quadratic nonlinearity)."""
    NT = 4*K+4
    taus = 2*np.pi*np.arange(NT)/NT
    def at(t, F):
        S = F[0].astype(complex).copy()
        for k in range(1, K+1):
            S = S + F[k]*np.exp(1j*k*t) + conj_harm(F[k])*np.exp(-1j*k*t)
        return S
    Nt = [adv(g, M, at(t, PSI), at(t, OM), g.dxi) for t in taus]
    out = []
    for k in range(K+1):
        acc = sum(Nt[i]*np.exp(-1j*k*taus[i]) for i in range(NT))/NT
        out.append(acc)
    return out

def rowops(g, FIELD, PDE, fld, psi=None, data=None):
    """Return the residual array with BC/matching rows overwritten.
    FIELD : the field itself (NR, nm)          PDE : its PDE residual (NR, nm)
    fld = 'psi' : wall -> psi ;  outer -> psi - data ;  interfaces -> C^0 (inner end) / C^1 (outer end)
    fld = 'om'  : wall -> d_xi psi ;  outer -> om - data ;  interfaces -> C^0 / C^1 on om"""
    J1 = g.J+1; out = PDE.copy()
    dpsi = g.dxi(psi) if fld == 'om' else None
    dF = g.dxi(FIELD)
    for e in range(g.E):
        base = e*J1; inner, outer = base+g.J, base+0
        if e == 0:
            out[inner] = psi[inner] if fld == 'psi' else dpsi[inner]        # wall rows
        else:
            out[inner] = FIELD[inner] - FIELD[base-J1]                      # C^0 match with previous element
        if e == g.E-1:
            out[outer] = FIELD[outer] - (0 if data is None else data)       # outer Dirichlet
        else:
            out[outer] = dF[outer] - g.dxi(FIELD)[(e+1)*J1 + g.J]           # C^1 match with next element
    return out

def resid(g, M, PSI, OM, Om, K, nu, G3e2, outer_data=None):
    """Full scaled residual. G3e2 = sparse matrix of  u -> G3 @ (e^{2 xi} u)  applied per radial node.
    Returns list of (psi-residual, om-residual) for k = 0..K."""
    from block import poisson_block
    if not hasattr(resid, '_L'):
        resid._L, resid._pde, resid._G3 = poisson_block(g, M)
    L, G3 = resid._L, resid._G3
    nm = 2*M+1; e2 = np.exp(2*g.xi)
    N = nonlin(g, M, PSI, OM, K)
    out = []
    for k in range(K+1):
        Lp = (L @ PSI[k].ravel()).reshape(g.NR, nm)
        Lo = (L @ OM[k].ravel()).reshape(g.NR, nm)
        src = (e2[:, None]*OM[k]) @ G3.T.toarray() if False else np.stack([G3 @ (e2[i]*OM[k][i]) for i in range(g.NR)])
        pde_psi = Lp + src
        srco = np.stack([G3 @ (e2[i]*OM[k][i]) for i in range(g.NR)])
        pde_om = nu*Lo - 1j*k*Om*srco - N[k]
        od = outer_data if (k == 0 and outer_data is not None) else None
        out.append((rowops(g, PSI[k], pde_psi, 'psi', psi=PSI[k], data=od),
                    rowops(g, OM[k],  pde_om,  'om',  psi=PSI[k])))
    return out

def nonlin_lin(g, M, PSI, OM, dPSI, dOM, K):
    """Derivative of N_k: sum_{k'} [ adv(dpsi_{k'}, om_{k-k'}) + adv(psi_{k'}, dom_{k-k'}) ]  (pseudo-spectral)."""
    NT = 4*K+4; taus = 2*np.pi*np.arange(NT)/NT
    def at(t, F):
        S = F[0].astype(complex).copy()
        for k in range(1, K+1): S = S + F[k]*np.exp(1j*k*t) + conj_harm(F[k])*np.exp(-1j*k*t)
        return S
    Nt = [adv(g, M, at(t,dPSI), at(t,OM), g.dxi) + adv(g, M, at(t,PSI), at(t,dOM), g.dxi) for t in taus]
    return [sum(Nt[i]*np.exp(-1j*k*taus[i]) for i in range(NT))/NT for k in range(K+1)]

def jvp(g, M, PSI, OM, Om, dPSI, dOM, dOm, K, nu):
    """Matrix-free Jacobian-vector product of resid()."""
    from block import poisson_block
    if not hasattr(resid, '_L'): resid._L, resid._pde, resid._G3 = poisson_block(g, M)
    L, G3 = resid._L, resid._G3
    nm = 2*M+1; e2 = np.exp(2*g.xi)
    dN = nonlin_lin(g, M, PSI, OM, dPSI, dOM, K)
    out = []
    for k in range(K+1):
        Lp = (L @ dPSI[k].ravel()).reshape(g.NR, nm)
        Lo = (L @ dOM[k].ravel()).reshape(g.NR, nm)
        s_d = np.stack([G3 @ (e2[i]*dOM[k][i]) for i in range(g.NR)])
        s_0 = np.stack([G3 @ (e2[i]*OM[k][i])  for i in range(g.NR)])
        pde_psi = Lp + s_d
        pde_om  = nu*Lo - 1j*k*Om*s_d - 1j*k*dOm*s_0 - dN[k]
        out.append((rowops(g, dPSI[k], pde_psi, 'psi', psi=dPSI[k]),
                    rowops(g, dOM[k],  pde_om,  'om',  psi=dPSI[k])))
    return out

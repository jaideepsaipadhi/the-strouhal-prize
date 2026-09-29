"""End-to-end: the SCALED residual computed two independent ways must agree.
 (a) assembled sparse L (Kronecker, banded angular) + matrix-free adv()
 (b) direct collocation with grid.py's lap/dxi/dtheta in physical space
Residual of the steady vorticity equation:  R = nu Lap om - J(psi,om),  scaled by g'^3 e^{2 xi}:
     R_scaled = nu [g'^3 om_xixi + g' om_phiphi - g'' om_phi]  -  g'^2 (psi_xi om_phi - psi_phi om_xi)
"""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from block import poisson_block, WA
from advect import adv, c2p, p2c
nu = 2/60.
for (E,J,M) in ((6,16,16),(10,20,24)):
    g = Grid(Rn=50.0, E=E, J=J, Nphi=4*M+2, a=WA); nm=2*M+1; N=g.Nphi
    phi=2*np.pi*np.arange(N)/N; th=phi-g.a*np.sin(phi); gp=1-g.a*np.cos(phi)
    # smooth test fields (band-limited in theta so both routes are exact)
    PS = np.outer(np.exp(-0.3*g.xi)*(1+0.2*g.xi), 1+0.4*np.cos(2*th)+0.1*np.sin(th))
    OM = np.outer(np.exp(-0.5*g.xi), 0.7+0.3*np.sin(3*th)+0.2*np.cos(th))
    def coef(Fphys):
        C=np.fft.fft(Fphys,axis=1)/N; return np.stack([C[:,m % N] for m in range(-M,M+1)],axis=1)
    ps_c, om_c = coef(PS), coef(OM)
    # (a) assembled
    L,pde,G3 = poisson_block(g, M)
    lin = (L @ om_c.ravel()).reshape(g.NR, nm)
    Aterm = adv(g, M, ps_c, om_c, g.dxi)
    Ra = nu*lin - Aterm
    # (b) collocation
    lapOM = g.lap(OM)                                  # true Laplacian
    Jphys = np.exp(-2*g.xi)[:,None]*(g.dxi(PS)*g.dtheta(OM) - g.dtheta(PS)*g.dxi(OM))
    Rb_phys = (gp**3*np.exp(2*g.xi)[:,None])*(nu*lapOM - Jphys)
    Ra_phys = np.real(c2p(Ra, N))
    msk = np.ones(g.NR, bool)
    for e in range(g.E):
        msk[e*(J+1)] = False; msk[e*(J+1)+J] = False    # skip rows the assembly replaced (BC/matching)
    err = np.abs(Ra_phys[msk]-Rb_phys[msk]).max()/np.abs(Rb_phys[msk]).max()
    print(f'E={E} J={J} M={M}: PDE-row residual agreement, rel err {err:.3e}')

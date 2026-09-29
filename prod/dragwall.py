"""Wall-traction drag functional -- replaces glue.d_trace, which vanishes identically on solutions.

At r = a = 1 with no-slip (u = 0), the wall vorticity is om_w = d u_th/dr, the viscous tangential stress is
mu*om_w, and the theta-momentum equation at the wall gives  dp/dth = -mu a (d om/dr)|_w.  Then
    F_x = a * closed_int ( -p cos th  -  mu om_w sin th ) dth
and integrating the pressure term by parts (closed_int p cos th dth = closed_int (dp/dth) sin th dth):

    F_x = nu * closed_int [ d om/dr - om ]_{r=1} sin(th) dth        (a = 1, rho = 1, mu = nu)

In xi = ln r, d/dr = e^{-xi} d/dxi = d/dxi at r = 1. The integral in theta is closed_int f dth = int f g'(phi) dphi.
With d = 2a = 2 and U = rho = 1, C_D = F_x / ((1/2) rho U^2 d) = F_x, so this returns C_D directly.

LINEAR in om, so its covector is constant -- the drag bordering stays rank one.
"""
import numpy as np


def d_wall(g, M, OM):
    N = g.Nphi; phi = 2*np.pi*np.arange(N)/N
    th = phi - g.a*np.sin(phi); gp = 1 - g.a*np.cos(phi)
    wall = g.J                                        # radial index of the wall node (element 0, local J)
    F = np.zeros((g.NR, N), dtype=complex)
    for j, m in enumerate(range(-M, M+1)): F[:, m % N] = OM[:, j]
    om = np.real(np.fft.ifft(F, axis=1)*N)
    om_xi = g.dxi(om)[wall]
    return np.sum((om_xi[wall*0:] if False else om_xi - om[wall])*np.sin(th)*gp)*(2*np.pi/N)


def d_wall_covector(g, M, nu):
    """d_wall is LINEAR in om and touches only the FIRST element. Returns v with nu*d_wall = <v, om_elem0>."""
    J1 = g.J + 1; nm = 2*M + 1; N = g.Nphi
    ms = np.arange(-M, M+1)
    phi = 2*np.pi*np.arange(N)/N
    th = phi - g.a*np.sin(phi); gp = 1 - g.a*np.cos(phi)
    sg = np.fft.fft(np.sin(th)*gp)/N
    sg_m = np.array([sg[m % N] for m in ms])
    Dx = g.Dxi[0][g.J, :]                              # d/dxi row at the wall node (local index J of element 0)
    v = np.zeros((J1, nm), complex)
    for a in range(J1):
        v[a, :] += 2*np.pi*Dx[a]*np.conj(sg_m)         # the d om/dxi term
    v[g.J, :] += -2*np.pi*np.conj(sg_m)                # the -om term (wall node only)
    return nu*v.ravel()

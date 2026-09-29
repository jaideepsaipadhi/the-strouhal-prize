"""MMS for the 2-D interior, with the manufactured solution's derivatives taken ANALYTICALLY.
(The first version differentiated the manufactured om numerically to build f; near the radial
boundaries that nested np.gradient is the least accurate object in the test and it capped the measured
rate at ~1. The base-flow derivatives dOm0_* are deliberately left NUMERICAL and shared with the matrix,
so the test measures the discretisation of the OPERATOR and not the base flow.)

psi = g(r) A(th),  g = s^2 e^{-s/2} (s = r-1),  A = cos 2th + 0.5 sin th.
g vanishes to 2nd order at s=0, so psi = d_r psi = 0 on the cylinder EXACTLY."""
import numpy as np, scipy.sparse.linalg as spla, interior2d as I2

def fields(r, th):
    s = r - 1.0; E = np.exp(-s/2)
    g    = s**2*E
    g1   = E*(2*s - s**2/2)
    g2   = E*(2 - 2*s + s**2/4)
    g3   = E*(-3 + 1.5*s - s**2/8)
    g4   = E*(3 - s + s**2/16)
    A    =  np.cos(2*th) + 0.5*np.sin(th)
    A1   = -2*np.sin(2*th) + 0.5*np.cos(th)
    A2   = -4*np.cos(2*th) - 0.5*np.sin(th)
    A3   =  8*np.sin(2*th) - 0.5*np.cos(th)
    A4   = 16*np.cos(2*th) + 0.5*np.sin(th)
    return g,g1,g2,g3,g4,A,A1,A2,A3,A4

def run(Nr, Nt, Rn=8.0, Re=50.0, k=1, Om=0.4):
    nu = 2.0/Re; lam_e = 1j*k*Om
    A_, r, th, Om0 = I2.assemble(Nr, Nt, Rn, nu, lam_e)
    R, TH = np.meshgrid(r, th, indexing='ij'); dth = th[1]-th[0]
    Ur, Ut = I2.base_flow(R, TH)
    dOm0_dr = np.gradient(Om0, r, axis=0, edge_order=2); dOm0_dth = I2.dth_op(Om0, dth)
    g,g1,g2,g3,g4,Aa,A1,A2,A3,A4 = fields(R, TH)
    ps = g*Aa
    P  = g2 + g1/R;              Q  = g/R**2
    P1 = g3 + g2/R - g1/R**2;    Q1 = g1/R**2 - 2*g/R**3
    P2 = g4 + g3/R - 2*g2/R**2 + 2*g1/R**3
    Q2 = g2/R**2 - 4*g1/R**3 + 6*g/R**4
    om    = -(P*Aa + Q*A2)
    om_r  = -(P1*Aa + Q1*A2)
    om_th = -(P*A1 + Q*A3)
    lap_om= -((P2 + P1/R)*Aa + (Q2 + Q1/R + P/R**2)*A2 + (Q/R**2)*A4)
    ur = g*A1/R; ut = -g1*Aa
    f = (nu*lap_om - Ur*om_r - Ut*om_th/R - (ur*dOm0_dr + ut*dOm0_dth/R) - lam_e*om)
    n = Nr*Nt
    b = np.zeros(2*n, complex); b[n:] = f.ravel()
    xe = np.concatenate([ps.ravel(), om.ravel()]); Ax = A_ @ xe
    for j in range(Nt):
        for i in (0, Nr-1):
            b[i*Nt+j] = Ax[i*Nt+j]; b[n+i*Nt+j] = Ax[n+i*Nt+j]
    sol = spla.spsolve(A_.tocsc(), b)
    return (np.abs(sol[:n]-ps.ravel()).max()/np.abs(ps).max(),
            np.abs(sol[n:]-om.ravel()).max()/np.abs(om).max())

print("MMS, 2-D interior (annulus, cylinder EXACT, mode-coupled, Woods wall). Rn=8, Re=50, k=1")
prev = None
for (Nr,Nt) in ((41,32),(81,64),(161,128),(321,256)):
    ep, eo = run(Nr,Nt)
    o = ("%.2f" % np.log2(prev/max(ep,eo))) if prev else " -- "
    print("   Nr=%4d Nt=%4d   err(psi) %.3e   err(om) %.3e   order %s" % (Nr,Nt,ep,eo,o))
    prev = max(ep,eo)

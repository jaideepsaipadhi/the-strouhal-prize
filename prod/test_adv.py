"""J(psi,om) for psi = r^p cos(m th), om = r^q sin(n th):
   J = r^{p+q-2} [ p n cos(m th) cos(n th) + m q sin(m th) sin(n th) ]   (exact)"""
import numpy as np, sys
sys.path.insert(0,'/root/cyl/prod'); from grid import Grid; from advect import adv, c2p, WA
for (E,J,M) in ((6,16,16),(10,20,24),(12,20,32)):
    g = Grid(Rn=50.0, E=E, J=J, Nphi=4*M+2, a=WA); nm=2*M+1
    N = g.Nphi; phi=2*np.pi*np.arange(N)/N; th = phi - g.a*np.sin(phi)
    def coef(f):
        c=np.fft.fft(f)/N; return np.array([c[mm % N] for mm in range(-M, M+1)])
    p,q,mm,nn = 3,2,2,3
    psi = np.outer(np.exp(p*g.xi), coef(np.cos(mm*th)))
    om  = np.outer(np.exp(q*g.xi), coef(np.sin(nn*th)))
    out = adv(g, M, psi, om, g.dxi)
    ex_phys = np.outer(np.exp((p+q-2)*g.xi), p*nn*np.cos(mm*th)*np.cos(nn*th) + mm*q*np.sin(mm*th)*np.sin(nn*th))
    gp3 = (1-g.a*np.cos(phi))**3
    # adv returns g'^3 e^{2 xi} J  (since g'^2(psi_xi om_phi - psi_phi om_xi) = g'^3 (psi_xi om_th - psi_th om_xi))
    got = np.real(c2p(out, N))
    tgt = gp3[None,:] * ex_phys * np.exp(2*g.xi)[:,None]
    print(f'E={E} J={J} M={M}: rel err {np.abs(got-tgt).max()/np.abs(tgt).max():.3e}')

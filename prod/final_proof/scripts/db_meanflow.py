"""db_meanflow.py -- 135: sample the REAL Re=65 orbit (dnsval/pol_k16.npz, 16,10,48,16, |R|=4.8e-11) on the
log-polar (xi, th) grid used by ke_resolvent / lr_near.  Writes db_orbit_R{R}_h{h}_N{N}.npz with
  PS0, OM0 : time-mean psi, omega = -Lap psi (base (r-2+1/r) sin th included), real
  PS1, OM1 : k = +1 harmonic (complex; psi = sum_k PS_k e^{ik tau}), used for the Omega-border column / phase row
  Om       : orbit frequency.   Exact basis derivatives (no FD).  < 30 s.
usage: python3 db_meanflow.py R hx Nth"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'gal'))
import gal_core as gc, gal_bc as gb
R, hx, Nth = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
x = np.load('/root/cyl/dnsval/pol_k16.npz')['x']; size = '16,10,48,16'
c, Om = gc.unpack_x(x, size); core = gc._core_for(size); B = core.basis
K = (c.shape[0]-1)//2; M = (c.shape[1]-1)//2
n = int(round(np.log(R)/hx)); hx = np.log(R)/n; xi = hx*np.arange(n+1); r = np.exp(xi); th = 2*np.pi*np.arange(Nth)/Nth
P = [B.eval(r, d) for d in range(3)]; ms = np.arange(-M, M+1); E = np.exp(1j*np.outer(ms, th))
def harm(k):
    cm = c[K+k]                                   # (2M+1, n)
    f0 = cm@P[0].T; f1 = cm@P[1].T; f2 = cm@P[2].T  # (2M+1, nr)
    lap = f2 + f1/r - (ms[:, None]**2)*f0/r**2
    return (f0.T@E), (-(lap.T@E))
PS0, OM0 = harm(0); PS1, OM1 = harm(1)
fb = [gb.psi_base_radial(r, d) for d in range(3)]
PS0 = PS0.real + np.outer(fb[0], np.sin(th)); OM0 = OM0.real - np.outer(fb[2] + fb[1]/r - fb[0]/r**2, np.sin(th))
print(f"Om={Om:.6f}  |imag k0|={abs(harm(0)[0].imag).max():.1e}  PS0(R,pi/2)/R={PS0[-1, Nth//4]/R:.4f}  "
      f"max|OM0 wall|={abs(OM0[0]).max():.3f}  max|PS1|={abs(PS1).max():.3f}  max|OM1|={abs(OM1).max():.3f}")
np.savez(os.path.join(HERE, f'db_orbit_R{R:g}_h{hx:.4g}_N{Nth}.npz'), xi=xi, th=th, PS0=PS0, OM0=OM0, PS1=PS1, OM1=OM1, Om=Om)

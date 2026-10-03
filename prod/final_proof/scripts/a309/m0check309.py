"""309 sec.1: the m = 0 edge under GAL_BC_M0=DTN admits the circulation mode psi = Gamma log r exactly (rows A/B vanish on it,
row A is not imposed at m = 0), while 0F rejects it (swirl row = R psi_0'(R) = Gamma).  usage: python3 m0check309.py [M=24] [R=300]"""
import sys, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'gal'))
M = int(sys.argv[1]) if len(sys.argv) > 1 else 24; R = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
import gal_bc as gb
cl = gb.Closure(M, R, dtn='symbol', wake_source=False)
T = np.zeros((4, 2 * M + 1), complex)
T[:, M] = [np.log(R), 1 / R, -1 / R ** 2, 2 / R ** 3]          # psi = log r, m = 0 (Gamma = 1)
om, omr = gb.omega_from_psi(T, R, M)
print(f"omega, omega_r of log r at R: max {np.abs(om).max():.2e}, {np.abs(omr).max():.2e}")
for mode in ('DTN', '0F'):
    os.environ['GAL_BC_M0'] = mode
    for k in (0,):
        A1, B1 = cl.rows(k, 0.47, T, D=0.0); A0, B0 = cl.rows(k, 0.47, 0 * T, D=0.0)
        A, Bw = A1 - A0, B1 - B0                                   # linear part (drop the affine uniform-flow source)
        nz = np.arange(2 * M + 1) != M
        print(f"GAL_BC_M0={mode}: imposed rows on Gamma log r: max|row A (m!=0)| = {np.abs(A[nz]).max():.2e}, "
              f"max|row B / swirl (all m)| = {np.abs(Bw).max():.3e}  (m=0 slot {Bw[M]:.3e})")

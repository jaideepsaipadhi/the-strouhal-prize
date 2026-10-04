"""k0b_chk.py -- 130: discretisation checks of k0b_ops (FLOAT). (i) P (box padding) and cell-averaging convergence of
||S div T|| for a fixed wake-shaped datum; (ii) comparison with the PROVED bound nu^-1||T||_2 + c_nu||T||_1."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k0b_ops as O, k0b_mean as MF
R1, Xin = 100., 200.
for (hx, hy, P) in ((4, 1, 3), (4, 1, 5), (4, 1, 8), (2, 0.5, 3), (2, 0.5, 5)):
    b = O.Box(R1, Xin, 60., hx, hy, P=P)
    w1, w2 = MF.osn_w(b.X, b.Y, 1.466)
    K = O.Kop(b, w1, w2, 'free')
    # fixed test field: u = (0, g) with g a smooth bump of width 20 centred on the wake at x=150
    g = np.exp(-((b.X-150)**2/400 + b.Y**2/100))
    u = np.array([0*g, g]); T = K.T(u)
    nrm = K.apply_field(u)
    T2 = np.sqrt(np.sum(T**2)*hx*hy); T1 = np.sum(np.sqrt(np.sum(T**2, 0)))*hx*hy
    nu = O.nu; cnu = np.sqrt(2*np.pi*np.arcsinh(nu)/nu**2)/(2*np.pi)
    # same with cell averaging disabled (point sampling)
    b.mask_avg[:] = False; b.avg_i = (np.array([], int), np.array([], int)); b.Ravg = np.zeros((0, 0, 3, 3))
    nrm_pt = K.apply_field(u)
    print(f"hx={hx} hy={hy} P={P}: ||S div T||={nrm:.5f}  (point-sampled {nrm_pt:.5f})  "
          f"bound nu^-1|T|2 + c_nu|T|1 = {T2/nu:.3f} + {cnu*T1:.3f}", flush=True)

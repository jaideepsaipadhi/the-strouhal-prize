# 30_WALL_WIENER §5: the x̄-datum ||tau||_{A(theta,t)} = space-time Wiener norm of the WALL VORTICITY (tau = d_r u_theta|_{r=1}
# = omega|_{r=1}, PROVED in 30 §1), in the physical angle theta (NOT the stretched phi: theta = phi - a0 sin phi at xi = 0).
# Outputs (FLOAT, INDICATIVE):
#   Wiener sums  A0 = sum_{j,m} rho^|j| |tau_jm|,  A1 = sum rho^|j| |m||tau_jm|  (theta-Fourier by fine quadrature),
#   the Sobolev upper bound  sum_j rho^|j| (|tau_j0| + (pi/sqrt3) ||d_theta tau_j||_{L2(dtheta/2pi)})  (the rigorous ROUTE: an
#   interval version needs only the trig-poly coefficients and the Poisson expansion of 1/(1 - a0 cos phi)), and sup|tau|.
# Usage: python3 tau_wiener.py ORBIT.npy N Np K [rho]     (spec_core.py must be importable; ~1 s)
import sys, math
import numpy as np
sys.path.insert(0, '/root/cyl/prod'); sys.path.insert(0, '.')
import spec_core as sc
fn, N, Np, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rho = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
S = sc.Spec(N, Np, K)
x = np.load(fn)
psi, om = S.unpack(x)[:2]
tau = om[:, 0, :]                          # (NT, Np): wall vorticity on the (tau, phi) grid; xi = 0 there
assert abs(S.xi[0]) < 1e-14
a0 = S.a[0]
NT = tau.shape[0]
th = np.fft.fft(tau, axis=0)/NT            # time harmonics j (fft order)
jj = np.round(np.fft.fftfreq(NT, 1.0/NT)).astype(int)
# trig interpolant in phi, evaluated on a fine phi grid, then theta-Fourier coefficients by quadrature in phi:
#   tau_hat_{j,m} = (1/2pi) int tau_j(phi) e^{-i m theta(phi)} (1 - a0 cos phi) dphi
cph = np.fft.fft(th, axis=1)/Np; mp = np.round(np.fft.fftfreq(Np, 1.0/Np)).astype(int)
F = 4096; ph = 2*np.pi*np.arange(F)/F
tj = np.array([np.sum(cph[i][:, None]*np.exp(1j*mp[:, None]*ph[None, :]), axis=0) for i in range(NT)])
theta = ph - a0*np.sin(ph); Th = 1 - a0*np.cos(ph)
M = 200; ms = np.arange(-M, M+1)
A0 = A1 = SOB = 0.0; rows = []
for i in range(NT):
    c = np.array([np.mean(tj[i]*np.exp(-1j*m*theta)*Th) for m in ms])
    w = rho**abs(jj[i])
    A0 += w*np.sum(np.abs(c)); A1 += w*np.sum(np.abs(ms)*np.abs(c))
    dth = np.gradient(tj[i], ph)/Th        # d tau/d theta = (d tau/d phi)/Th
    L2 = math.sqrt(np.mean(np.abs(dth)**2*Th))
    SOB += w*(abs(c[M]) + math.pi/math.sqrt(3)*L2)
    rows.append((jj[i], np.sum(np.abs(c)), np.max(np.abs(tj[i])), np.abs(c[-10:]).max()))
print("file %s  N=%d Np=%d K=%d  a0 = %.4f  rho = %.3f" % (fn, N, Np, K, a0, rho))
for r in sorted(rows): print("  j=%3d  sum_m|tau_jm| = %8.4f   sup_phi|tau_j| = %8.4f   (|m|~200 tail %.1e)" % r)
print("||tau||_A    = %.4f   ||d_theta tau||_A = %.4f   Sobolev bound = %.4f   sup|tau| = %.4f"
      % (A0, A1, SOB, np.max(np.abs(tau))))

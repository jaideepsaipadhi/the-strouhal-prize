# 44 §4.4: end-to-end check of the brow_cz bound against a DIRECT evaluation of the layer gradient for test data.
#   data: F_r(rho,phi) = f(phi) = |phi|^alpha - mean  on a thin band of circles (h <= 1), F_th = 0 (and the swapped case);
#   direct: a_n = sum_rho w A_n(rho) F_n (exact kernels, n <= 4096), then max over r_e in a grid, theta of Wmax(r_e)|grad omega_l|.
#   bound: sum_rho w [PS_Nc(rho) ||f||_2 + HC_Nc(rho) h]   (brow_cz, fixed N_c, and the per-rho best).  FLOAT.
import sys; sys.argv = ['x', '0.42', '26', '1024']
import math, numpy as np
from scipy.special import kve
import brow_cz as B
import wallblock_parseval as WP
from wallblock_kernels import kernels, kap, K_ratios, nu
al = 0.75; k = 26; s = B.s_of(k)
Nd = 4096; M = 16384
phi = 2*np.pi*np.arange(M)/M; phw = np.abs(np.angle(np.exp(1j*phi)))
f = phw**al; f = f - f.mean(); fn = np.fft.fft(f)/M; L2 = math.sqrt(np.mean(f*f))
def grad_at(re, N):
    kk = kap(s); z = np.array([kk*re])
    pz = K_ratios(z, N + 1)[:, 0]; pk = K_ratios(np.array([kk]), N + 1)[:, 0]
    lg0 = np.log(kve(0, z[0])/kve(0, kk)) - (z[0] - kk)
    lg = lg0 + np.cumsum(np.log(pz[0:N]) - np.log(pk[0:N]))
    n = np.arange(1, N + 1); g = np.exp(lg); gp = g*(n/re - kk*pz[1:N + 1])
    return gp, 1j*n*g/re
bands = {'in [0.99,1)': 1 - np.geomspace(1e-6, 1e-2, 40)[::-1], 'out (1,1.01]': 1 + np.geomspace(1e-6, 1e-2, 40),
         'out [1.05,1.3]': np.linspace(1.05, 1.3, 30), 'in [0.8,0.95]': np.linspace(0.8, 0.95, 30)}
for name, rb in bands.items():
    rb = np.sort(rb); w = WP.trap_w(rb)
    KK = kernels(s, rb, Nd); Ar = KK['Ar_T'] + KK['Ar_D']; At = KK['Ath_T'] + KK['Ath_D']
    for comp in ['r', 'th']:
        Akern = Ar if comp == 'r' else At
        n = np.arange(1, Nd + 1)
        ap = (Akern*w[None, :]).sum(1)*fn[1:Nd + 1]           # a_n, n > 0
        # n < 0: A_{-n} = conj-symmetric partner: A^r_{-n} = conj(A^r_n), A^th_{-n} = conj(A^th_n); F_{-n} = conj(F_n)
        am = np.conj(ap)
        best = 0.0
        for re in [1.0, 1 + 1e-4, 1 + 1e-3, 1 + 1e-2, 1.05, 1.2]:
            gr, gt = grad_at(re, Nd)
            cr = np.zeros(M, complex); ct = np.zeros(M, complex)
            cr[1:Nd + 1] = ap*gr; cr[-Nd:] = (am*np.conj(gr))[::-1]
            ct[1:Nd + 1] = ap*gt; ct[-Nd:] = (am*np.conj(gt))[::-1]
            vr = np.fft.ifft(cr)*M; vt = np.fft.ifft(ct)*M
            best = max(best, math.sqrt((1 + re)*(1 + 2*re))*np.max(np.hypot(np.abs(vr), np.abs(vt))))
        # bound
        WP.r_in = rb[rb < 1]; WP.r_out = rb[rb > 1]; WP.w_in = w[rb < 1]; WP.w_out = w[rb > 1]
        R = B.run(k, verbose=False)
        bnds = {Nc: float(np.sum((R['PS'][Nc]*L2 + R['HC'][Nc]*1.0)*R['wts'])) for Nc in [None, 4, 8, 64, 512]}
        bestb = float(np.sum(np.min(np.array([R['PS'][Nc]*L2 + R['HC'][Nc] for Nc in B.NCL]), axis=0)*R['wts']))
        print("%-15s datum %-2s: direct %9.2f | bound: " % (name, comp, best) +
              "  ".join("Nc=%s %9.2f" % (Nc, v) for Nc, v in bnds.items()) + " | per-rho best %9.2f  (direct/best %.3f)" % (bestb, best/bestb), flush=True)

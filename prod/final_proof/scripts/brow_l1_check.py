# 44 §3.5: checks of the brow_l1 angular-kernel assembly (FLOAT).
#  (1) the convolution kernel K_{r_e,rho}(phi) (mirror rule C_{-n} = sigma_o sigma_i C_n) reproduces the DIRECT mode-sum gradient
#      sum_n grad(g_|n|(r_e) e^{in th}) a_n,  a_n = A_n(rho).F_n  (A_{-n} = (A^r_n, -A^th_n)),  for random complex data F(rho, .);
#  (2) the weighted-Young bound sup_th W(r_e,th) int |K|_op wF dphi/2pi dominates |grad| for random data with |F| <= wF;
#      the ratio direct/bound is reported (<= 1 required).   Usage: python3 brow_l1_check.py
import sys; sys.argv = ['x']
import math, numpy as np
import brow_l1 as L
from wallblock_kernels import kernels
rng = np.random.default_rng(1)
k = 26; s = L.B.s_of(k); N = 256; M = 4096
th = 2*np.pi*np.arange(M)/M
for rho in [0.9, 0.999, 1.001, 1.1]:
    for re in [1.0, 1.0 + 0.3/s]:
        KK = kernels(s, np.array([rho]), N)
        Ar = (KK['Ar_T'] + KK['Ar_D'])[:, 0]; At = (KK['Ath_T'] + KK['Ath_D'])[:, 0]
        Gr, Gt, Hr, Ht = L.grads_at(s, re, N)
        E = {}
        for o, Go, so in [('r', Gr, 1), ('t', Gt, -1)]:
            for i_, Ai, si in [('r', Ar, 1), ('t', At, -1)]:
                full = np.zeros(M, complex); C = Go*Ai
                full[1:N + 1] = C; full[M - N:] = (so*si*C)[::-1]
                E[o + i_] = np.fft.ifft(full)*M
        wS, _ = L.wF('G', np.array([rho]), th); wS = wS[0]
        worst = 0.0; maxerr = 0.0
        for trial in range(6):
            u = rng.normal(size=(2, M)) + 1j*rng.normal(size=(2, M))
            if trial >= 3:   # adversarial-ish: align with the kernel at th0 = 0
                Ko = np.array([[E['rr'], E['rt']], [E['tr'], E['tt']]])     # (2,2,M) at phi
                u = np.conj(Ko[0])[:, (-np.arange(M)) % M]                    # F(-phi) ~ conj(K_r.(phi))
            u = u/np.maximum(np.sqrt(np.abs(u[0])**2 + np.abs(u[1])**2), 1e-300)
            F = u*wS[None, :]
            # direct mode sum
            Fh = np.fft.fft(F, axis=1)/M
            n = np.arange(1, N + 1)
            dr = np.zeros(M, complex); dt = np.zeros(M, complex)
            ap = Ar*Fh[0, n] + At*Fh[1, n]; am = Ar*Fh[0, -n] - At*Fh[1, -n]
            dr[n] = Gr*ap; dr[-n] = Gr*am; dt[n] = Gt*ap; dt[-n] = -Gt*am
            dr = np.fft.ifft(dr)*M; dt = np.fft.ifft(dt)*M
            # convolution with the kernel
            cr = np.fft.ifft(np.fft.fft(E['rr'])*np.fft.fft(F[0]) + np.fft.fft(E['rt'])*np.fft.fft(F[1]))/M
            ct = np.fft.ifft(np.fft.fft(E['tr'])*np.fft.fft(F[0]) + np.fft.fft(E['tt'])*np.fft.fft(F[1]))/M
            maxerr = max(maxerr, float(np.max(np.abs(cr - dr) + np.abs(ct - dt))/np.max(np.abs(dr) + np.abs(dt))))
            Wre = np.sqrt(L.Wsq(re, th))
            direct = float(np.max(Wre*np.hypot(np.abs(dr), np.abs(dt))))
            Kop = L.opnorm(E['rr'], E['rt'], E['tr'], E['tt'])
            bound = float(np.max(Wre*np.real(np.fft.ifft(np.fft.fft(Kop)*np.fft.fft(wS)))/M))
            worst = max(worst, direct/bound)
        print("rho=%.4f r_e=%.4f: kernel-vs-modesum rel err %.1e ; max direct/Young-bound over 6 data = %.3f" % (rho, re, maxerr, worst), flush=True)

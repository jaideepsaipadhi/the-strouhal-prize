# 44 §3.4: check of the tail extrapolation |A_n - M_n| <= eps0(N) (N/n) env(M_n), eps0(N) = max over the last 8 modes <= N
# (used by brow_cz / brow_l1 for n > N).  Computes the exact kernels up to 16 N and reports
#   max_{N < n <= 16N} [ |A_n - M_n| / env_n ] / [ eps0(N) N / n ]   (must be <= 1).   FLOAT.  Usage: python3 brow_eps_check.py
import sys; sys.argv = ['x', '0.42', '26', '256']
import math, numpy as np
import brow_cz as B
from wallblock_kernels import kernels, nu
for k in [26, 287, 3000]:
    s = B.s_of(k)
    for rho in [0.9, 0.99, 0.999, 0.99999, 1.00001, 1.001, 1.01, 1.1]:
        N0 = int(min(2048, max(64, math.ceil(80/abs(math.log(rho))))))
        worst = 0.0
        for N in sorted(set([64, 256, N0])):
            if N > N0: continue
            Nbig = min(16*N, 32768)
            KK = kernels(s, np.array([rho]), Nbig)
            Ar = (KK['Ar_T'] + KK['Ar_D'])[:, 0]; At = (KK['Ath_T'] + KK['Ath_D'])[:, 0]
            n = np.arange(1, Nbig + 1).astype(float)
            x, a, b = B.lead_ab(np.array([rho])); x, a, b = x[0], a[0], b[0]
            ln = n*math.log(x)
            xn = np.exp(ln)/(2*nu)
            Mr = (a - n*b)*xn; Mt = -1j*(1 + n*b)*xn
            env = np.sqrt((abs(a) + n*b)**2 + (1 + n*b)**2)*xn
            ok = env > 1e-280
            rel = np.where(ok, np.sqrt(np.abs(Ar - Mr)**2 + np.abs(At - Mt)**2)/np.where(ok, env, 1), 0)
            eps0 = rel[N - 8:N].max()
            ratio = (rel[N:]/(eps0*N/n[N:]))[ok[N:]]
            if ratio.size: worst = max(worst, float(ratio.max()))
            print("k=%5d s=%6.1f rho=%.5f N=%5d eps0=%.2e  max ratio over (N,%d] = %.3f" % (k, s, rho, N, eps0, Nbig,
                  float(ratio.max()) if ratio.size else float('nan')), flush=True)

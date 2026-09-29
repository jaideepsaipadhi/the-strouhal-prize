"""am_relax.py (137): amplitude-relaxation (Floquet) exponent of the Re=65 orbit from the 16,10,M=48 DNS approach
(ck_s1: t in [0,436], ck_s2: t in [736,1305], the run that seeded pol_k8/pol_k16). Per-period lift envelope A_n
(peak |Fy| per half period, Fix(S) => |Fy| peaks are equal on the orbit) and per-period mean drag. Deviations
e_n = A_n - A_inf are fitted by (i) log-linear rate on windows, (ii) matrix-pencil (Prony) on the period-sampled
sequence => Floquet multipliers mu_j = exp(lambda_j * T/2) (half-period sampling). IND (float, DNS-with-lagged-D)."""
import numpy as np, json
def load(f):
    z = np.load('/root/cyl/dnsval/' + f); return z['lift']
L1, L2 = load('ck_s1.npz'), load('ck_s2.npz')
T = 14.234608
def peaks(L):
    t, fx, fy = L[:, 0], L[:, 1], L[:, 2]
    i = np.where((np.abs(fy[1:-1]) > np.abs(fy[:-2])) & (np.abs(fy[1:-1]) >= np.abs(fy[2:])))[0] + 1
    # parabolic refine
    out = []
    for k in i:
        y0, y1, y2 = np.abs(fy[k - 1:k + 2]); den = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / den if den != 0 else 0
        out.append((t[k] + d * (t[1] - t[0]), y1 - 0.25 * (y0 - y2) * d))
    out = np.array(out)
    return out[out[:, 1] > 1e-3]
P1, P2 = peaks(L1), peaks(L2)
Ainf = np.median(P2[-40:, 1])
print('A_inf (lift half-amplitude, converged s2) = %.7f  spread %.1e' % (Ainf, np.ptp(P2[-40:, 1])))
print('half-period spacing check: median dt between peaks %.4f (T/2 = %.4f)' % (np.median(np.diff(P1[-40:, 0])), T / 2))
print('\n t      A_n        e_n=A_n-A_inf')
for tt, a in P1[P1[:, 0] > 200][::4]:
    print('%7.1f  %.6f  %+.3e' % (tt, a, a - Ainf))
for tt, a in P2[:12:4]:
    print('%7.1f  %.6f  %+.3e' % (tt, a, a - Ainf))
# (i) windowed log-linear rates on |e_n| (only where monotone sign)
print('\n(i) windowed rates d ln|e|/dt:')
t, e = P1[:, 0], P1[:, 1] - Ainf
for a, b in [(250, 300), (300, 350), (350, 400), (380, 436), (300, 436), (330, 436)]:
    s = (t >= a) & (t <= b) & (np.abs(e) > 0)
    if s.sum() > 3:
        p = np.polyfit(t[s], np.log(np.abs(e[s])), 1); print('  [%d,%d] rate %.4f  (sign changes %d)' % (a, b, p[0], (np.diff(np.sign(e[s])) != 0).sum()))
# (ii) matrix pencil on e_n (half-period samples) over the late window
def pencil(y, p):
    N = len(y); Lp = N // 2
    Y = np.array([y[i:i + Lp + 1] for i in range(N - Lp)])
    U, s, Vh = np.linalg.svd(Y, full_matrices=False)
    V = Vh[:p].T
    z = np.linalg.eigvals(np.linalg.pinv(V[:-1]) @ V[1:])
    Z = np.vander(z, N, increasing=True).T
    c = np.linalg.lstsq(Z, y, rcond=None)[0]
    return z, c, s[:p + 2] / s[0], np.linalg.norm(Z @ c - y) / np.linalg.norm(y)
print('\n(ii) matrix pencil on e_n (sampling T/2), lambda = ln(z)/(T/2):')
for a in (230, 260, 300):
    s = t >= a
    for p in (1, 2, 3, 4):
        z, c, sv, r = pencil(e[s], p)
        lam = np.log(z.astype(complex)) / (T / 2)
        o = np.argsort(-np.abs(c))
        print('  t>=%d p=%d fit-res %.2e  modes: ' % (a, p, r) + '; '.join('lam=%.4f%+.4fi |c|=%.1e' % (lam[k].real, lam[k].imag, abs(c[k])) for k in o))
# drag mean per period (k=0 channel)
print('\nper-period mean drag Cd:')
fx = L1[:, 1]; tt = L1[:, 0]
for a in np.arange(260, 430, 2 * T):
    s = (tt >= a) & (tt < a + T); print('  t=%.0f  <Cd>=%.6f' % (a, fx[s].mean()))

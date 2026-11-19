"""C_S closed form (Bessel K). Mode m >= 1, lambda = i k Omega, alpha = sqrt(lambda/nu) (Re > 0).
No-slip <=> int_1^oo s^{1-m} omega ds = 0 (Quartapelle). omega(1) = A K_m(alpha), A = -<q, h>/D, with
 h = (r^{-m} - K_m(alpha r)/K_m(alpha))/lambda-bar (adjoint), D = int s^{1-m} K_m(alpha s) ds = K_{m-1}(alpha)/alpha,
 <q,h> = <g, curl h> (h(1)=0) => sup_g |omega(1)|^2/||g||^2 = |K_m(alpha)|^2 ||grad h||^2 / |D|^2,
 ||grad h||^2 = 2pi int (|h'|^2 + m^2|h|^2/r^2) r dr = (2pi/nu) Re int Khat conj(h) r dr  (L h = -Khat/nu).
rho(m,k) = nu^2 2pi m |omega(1)|^2/||g||^2 (same normalisation as cs_float)."""
import mpmath as mp, sys
mp.mp.dps = 30
nu, Om = mp.mpf('0.04'), mp.mpf('0.3825')
def rho(m, k):
    lam = 1j * k * Om; al = mp.sqrt(lam / nu); alc = mp.conj(al); lamc = mp.conj(lam)
    Km = mp.besselk(m, al); D = mp.besselk(m - 1, al) / al
    # h for the adjoint: (lam-bar - nu L) h = r^{-m}, h(1)=0: h = (r^{-m} - K_m(alc r)/K_m(alc))/lamc ; L h = -Khat_c/nu with Khat_c = K_m(alc r)/K_m(alc)
    Kc = mp.besselk(m, alc)
    # ||grad h||^2 = 2pi * int (-L h) conj(h) r dr = (2pi/nu) int Khat_c * conj((r^{-m} - Khat_c)/lamc) r dr
    I1 = mp.besselk(m - 1, al) / al / mp.conj(Kc) * 0  # placeholder (not used)
    # int_1^oo Khat_c r^{1-m} dr = K_{m-1}(alc)/(alc Kc) ; int_1^oo Khat_c conj(Khat_c) r dr via Lommel with a = alc, b = al
    J1 = mp.besselk(m - 1, alc) / (alc * Kc)
    a, b = alc, al
    Kp = lambda z: -(mp.besselk(m - 1, z) + mp.besselk(m + 1, z)) / 2
    lom = -(b * mp.besselk(m, a) * Kp(b) - a * Kp(a) * mp.besselk(m, b)) / (a * a - b * b)   # int_1^oo r K_m(ar)K_m(br) dr (value at r=1, minus sign: upper limit 0)
    J2 = lom / (Kc * mp.conj(Kc))
    G2 = (2 * mp.pi / nu) * mp.re((J1 - J2) / lam)          # conj(1/lamc) = 1/lam
    return nu ** 2 * 2 * mp.pi * m * abs(Km) ** 2 * G2 / abs(D) ** 2 / (2 * mp.pi) ** 2
for k in [int(v) for v in sys.argv[1:]]:
    print(k, [(m, float(rho(m, k))) for m in (1, 4, 16, 32, 64, 128, 256)])
if not sys.argv[1:]:
    mp.mp.dps = 20; best = (0, 0, 0)
    for k in [60, 80, 120, 200, 400, 1000, 3000, 1e4, 1e5]:
        row = []
        for m in [1, 2, 4, 8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 512, 1024, 4096, 16384]:
            v = float(rho(m, k)); row.append(v); best = max(best, (v, m, k))
        print('k=%7g max_m rho = %.5f (argmax m = %d)' % (k, max(row), [1, 2, 4, 8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 512, 1024, 4096, 16384][row.index(max(row))]))
    print('grid sup rho = %.5f at m=%d k=%g' % best)

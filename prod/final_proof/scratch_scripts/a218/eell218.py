"""eell218.py -- 218 §3: final eps_ell and Neumann defect with the row planning values. Plain float arithmetic on
arb-closed coefficients (212 eell212.py: 9.0956e-3, 1.6401e-2, 1.4165e-3) and the row formulas of §2."""
from math import sqrt, pi
nu, R0 = 2/65, 200.0; nR = nu/R0; e0 = 0.1550518
aT, aD, aL = 9.0956e-3, 1.6401e-2, 1.4165e-3          # eps_ell = aT D_tau + aD D + aL D_L  (212, arb)
ch, al, be = 1.23463, 20.769, 11.253                     # c_h, m3 = al D + be D_tau (212/199, arb)
LkJ, CLT, cG = 4.66896, 1.3463, 1.14                     # window ||Lk||/D (arb), C_L~ proxy (arb, phi-class), c_G (IND)
Gwin = 1.8364
def row(t, dL, cq):
    lam_eps = e0*(CLT*((al+ch) + (be+1)*t) + cG*LkJ)
    lam = dL + lam_eps + cq
    Tx = sqrt(1 + 2*(t + ch))
    e = aT*t + aD + aL*lam + nR*Tx
    return lam_eps, lam, Tx, e, e*Gwin
print('lam_eps(t) = %.4f + %.4f t' % (e0*(CLT*(al+ch)+cG*LkJ), e0*CLT*(be+1)))
print('t=D_tau/Dhat | dL | cq | lam_eps | lam | T_x | eps_ell/Dhat | Neumann')
for t, dL, cq in ((1, 2.5, 3.5), (2, 2.5, 3.5), (8.5, 2.5, 3.5), (31.1, 2.5, 3.5), (35.2, 2.5, 3.5), (31.1, 2.5, 20), (50, 2.5, 3.5)):
    le, lam, Tx, e, n = row(t, dL, cq)
    print('%5.1f | %.2f | %.1f | %.3f | %.3f | %.3f | %.5f | %.4f' % (t, dL, cq, le, lam, Tx, e, n))
# threshold: Neumann < 1  <=>  eps_ell < 1/Gwin
a = aT + aL*e0*CLT*(be+1); b0 = aD + aL*(2.5 + 3.5 + e0*(CLT*(al+ch)+cG*LkJ))
print('eps_ell ~ %.5f t + %.5f (+T_x term); Neumann<1 iff t < %.1f (dL 2.5, cq 3.5)' % (a, b0, (1/Gwin - b0 - 5e-4)/a))
# unrouted-mass robustness term (if the G-component were kept in k1): (nu/R0)[|G''''| mu + (2|G''|+|G|) mu' + |G| mu'']
nG, nG2, nG4 = sqrt(2*sqrt(pi)), pi**0.25, sqrt(2*sqrt(pi)*24/16)
k = 2*sqrt(2*sqrt(pi/3))/(2*sqrt(pi))                    # |mu| <= eps * k * ||f||_H,  k = 2 ||e^{-eta^2/2}||_H / (2 sqrt pi)
n0, m2, m3 = 3.71793, 11.0, al+be                          # m2: Re-50 planning value (A_ROUND4 R12), m3 at D_tau = D
mu, mu1, mu2 = e0*k*n0, e0*k*(m2 + n0/2), e0*k*(m3 + m2 + n0/4)
print('k=%.4f |G|=%.4f |G2|=%.4f |G4|=%.4f ; unrouted cost = %.3e D' % (k, nG, nG2, nG4, nR*(nG4*mu + (2*nG2+nG)*mu1 + nG*mu2)))

# agrp_gamma_table.py -- rigorous (arb) evaluation of the A2 thresholds and amplification constants, round 3.
# Inputs: rigorous upper bounds Tbar >= ||T||, Cbar >= C_T from agrp_T_rigorous.py (full) / agrp_T0_even.py (S-symmetric).
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
from flint import arb, ctx
ctx.prec = 128
import sys
D = arb(_D); nu = arb(sys.argv[1] if len(sys.argv) > 1 else _NU); A = D / (4 * arb.pi() * nu).sqrt()
print('D', D, 'nu', nu)
cases = {'even T0 (S-symmetric, correct)': (arb('1.5663678'), arb('1.6056318')),
         'full T (int from -inf)': (arb('1.9998692'), arb('2.0353340'))}
print('A =', A)
def up(x): return '%.4f' % float(arb(x.upper()).mid())
for name, (Tb, Cb) in cases.items():
    print('\n==', name, ' Tbar', Tb, ' Cbar', Cb, '  threshold R0 > (2 A Cbar)^2 =', up((2 * A * Cb) ** 2))
    print(' R0  eps0  eps0*C  kappa1  c2   Gamma_exp(ref2)  delta0  Gamma_sharp  Gamma_g   Gamma_int')
    for Ri in [45, 50, 72, 100, 150, 200, 300, 400]:
        R0 = arb(Ri); e0 = A / R0.sqrt()
        if not (e0 * Cb < arb(1) / 2): print(Ri, ' below threshold'); continue
        k1 = e0 * Cb / (1 - e0 * Cb); c2 = (Tb / 2 + 1) / (1 - e0 * Tb)
        Gexp = (1 + e0 * Tb) * (2 * A * c2 / R0.sqrt()).exp() / (1 - e0 * Tb)
        d0 = (1 - k1) / 2 - e0 * c2
        # sharp: Gamma = (1+e0 T)/(1-e0 T) * exp( int_0^{e0} 2 max(0, c2(e) - (1-k1(e))/(2e)) de ), integrand increasing in e
        M = 4000; I = arb(0)
        for j in range(1, M + 1):
            e = e0 * j / M; k = e * Cb / (1 - e * Cb); cc = (Tb / 2 + 1) / (1 - e * Tb)
            v = 2 * (cc - (1 - k) / (2 * e)); vu = v.upper(); I += (arb(vu) if vu > 0 else arb(0)) * e0 / M
        Gsh = (1 + e0 * Tb) / (1 - e0 * Tb) * I.exp()
        # Gamma_g (sup-in-tau forcing): e^I/(1-e0 T) * min_{eps*} [2 ln(e0/eps*) + 1/delta(eps*)],  delta(eps*) > 0
        best = None
        for j in range(1, 400):
            es = e0 * j / 400; k = es * Cb / (1 - es * Cb); cc = (Tb / 2 + 1) / (1 - es * Tb); de = (1 - k) / 2 - es * cc
            if de > 0:
                val = 2 * (e0 / es).log() + 1 / de
                if best is None or val.upper() < best.upper(): best = val
        if d0 > 0 and (1 / d0).upper() < best.upper(): best = 1 / d0
        Gg = I.exp() / (1 - e0 * Tb) * best
        # Gamma_int: L1-in-time forcing constant when d0<=0: ||f|| <= Gsh ||f0|| + (e^I/(1-e0 T)) int ||g||
        Gi = I.exp() / (1 - e0 * Tb)
        print(Ri, up(e0), up(e0 * Cb), up(k1), up(c2), up(Gexp), up(d0), up(Gsh), up(Gg), up(Gi))

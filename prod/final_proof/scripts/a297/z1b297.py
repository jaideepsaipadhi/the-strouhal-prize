# 297 item 6: (b') booked in Z1_Mr via C_dtau.  Z1_b' = e0 * F0^r * C_dtau, C_dtau = m2 (chain dtau readout, window-L2 data norm; 264 R3).
# Two bookkeepings: FOLD (265: dtau in kappa; m2 = 12.2383, but then (b') is not removed) and UNFOLD (kappa = 1 in L_c: m2 = 11.1728, run UNFOLD_DTAU=1).
from flint import arb
e0 = 1/arb(300).sqrt(); K = arb('1.266553')
rows = {'f_r row (IND, 263 x kappa 282)': arb('0.382')*K, 'all-f0 row E (248, x kappa)': arb('2.74')*K}
def Z2(z00, zd):
    b = arb(z00)+arb(zd); return arb('1372.6')+b+arb('248.6')+(arb('1.538')**2-1)*b
for lab, m2, z00, zd in [('UNFOLD (consistent: kappa=1 everywhere)', '11.1728', '1.985', '10.589'), ('FOLD m2 (for comparison)', '12.2383', '2.121', '12.982')]:
    z2 = Z2(z00, zd); thr = arb('3.3e-7')*4*z2*294; budget = 1-thr.sqrt()
    print('[%s] C_dtau = m2 = %s | Z2 %s | threshold %s K_tr | Z1 budget (K_tr=1, eta=0) = %s' % (lab, m2, z2.str(7), thr.str(6), budget.str(6)))
    for rl, F0 in rows.items():
        epf = e0*F0; z1 = epf*arb(m2)
        print('   %-34s eps_f = e0 F0 = %s  Z1_b\' = %s  (%s of budget)  ; F0 needed for whole budget <= %s'
              % (rl, epf.str(6), z1.str(6), (z1/budget).str(4), (budget/(e0*arb(m2))).str(5)))

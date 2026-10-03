# 292 item 1: how much a_U + sup|w_A| the 273 cell factor tolerates. T(dbar) = (I1+I2+0.5 I3)/(1-dbar I3), arb rows of 273 / v62a.
# Threshold (237/273): 2 lnB - 133.9 + ln T < 0. Oseenlet part of dbar: 1.608232*D/sqrt(r_min) (215, arb, all r>=1, monotone r^-1/2).
import math
rows = {'tau1 300x1200': (71.323, 109.618, 2.2818), 'tau1 600x2400': (68.88, 103.96, 2.229),
        'tau0 600x2400': (52.26, 84.13, 2.128)}
lnBLip = {2.51: 9.9, 33.4: 18.7, 64.1: 27.7}                      # 237 T_G table
osl = lambda D, rmin: 1.608232*D/math.sqrt(rmin)
print('Oseenlet dbar part (r >= R0-1): ' + ' '.join('R0 %d D %.4f: %.5f' % (R0, D, osl(D, R0-1)) for R0 in (200, 300) for D in (1.3635, 1.47)))
for name, (I1, I2, I3) in rows.items():
    N = I1+I2+0.5*I3
    T = lambda d: N/(1-d*I3)
    print('\n[%s] absorption limit dbar < %.4f' % (name, 1/I3))
    for d in (0.167, 0.2, 0.25, 0.3, 0.35, 0.40, 0.42):
        lnBmax = (133.9-math.log(T(d)))/2
        dp = 2.51+(lnBmax-9.9)/0.295
        print('  dbar %.3f  T %8.1f  C_g-eq %6.2f  lnB < %.2f  (=> delta_p <= %.0f via 237 slope)' % (d, T(d), T(d)/(13*math.e), lnBmax, dp))
    # dbar allowed for: (a) 237 budget C_g<=10; (b) lnB_Lip(delta_p 64.1)=27.7 with absorption 1-dbar I3 >= 0.1
    da = (1-N/(130*math.e))/I3
    print('  dbar_max: C_g<=10 budget %.4f ; absorption 0.9 cap %.4f' % (da, 0.9/I3))
    for R0 in (200, 300):
        print('    R0 %d D 1.47: room for a_U+sup|w_A|: budget %.4f , absorption-0.9 %.4f ; (D 1.3635: %.4f / %.4f)'
              % (R0, da-osl(1.47, R0-1), 0.9/I3-osl(1.47, R0-1), da-osl(1.3635, R0-1), 0.9/I3-osl(1.3635, R0-1)))

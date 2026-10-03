# 297 item 4: arb assembly of the 291 budget with b0_A from 293 (+297 tail correction). Inputs from run297.log / comp272.
from flint import arb
import math
print('lnB threshold (a_U+sup|w_A| <= 0.0633 => dbar = 0.1367+0.0633 = 0.2; T from 292 rows, 600x2400):')
for lab,(I1,I2,I3) in {'tau1':('68.88','103.96','2.229'),'tau0':('52.26','84.13','2.128')}.items():
    dbar = arb('1.608232')*arb('1.47')/arb(299).sqrt() + arb('0.0633')
    T = (arb(I1)+arb(I2)+arb(I3)/2)/(1-dbar*arb(I3))
    thr = (arb('133.9')-T.log())/2
    print('  %s dbar %s T %s lnB < %s margin to 64.0: %s' % (lab, dbar.str(6), T.str(6), thr.str(8), (thr-64).str(5)))
for lab, z00, zdef in [('293 A (tail uncorrected)', '2.106', '12.875'), ('297 (tail-corrected)', '2.121', '12.982')]:
    base = arb(z00)+arb(zdef)
    Z2 = arb('1372.6')+base+arb('248.6')+(arb('1.538')**2-1)*base
    print('\n[%s] Z2_00 %s Z2_def %s core %s Z2 = %s' % (lab, z00, zdef, ((arb('1.538')**2-1)*base).str(5), Z2.str(8)))
    for b in (260, 294):
        print('  b %d: Ymax/[(1-Z1)^2(1-eta)] = %s ; NK iff (1-Z1)^2(1-eta)/K_tr >= %s' % (b, (1/(4*Z2*b)).str(6), (arb('3.3e-7')*4*Z2*b).str(6)))

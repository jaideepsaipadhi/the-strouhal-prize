from flint import arb
for T in ['313.92','239.28']: print('lnB thr T=%s: %s'%(T,((arb('133.9')-arb(T).log())/2).str(8)))
Z2=arb('1372.6')+arb('1.734')+arb('10.483')+arb('248.6')+(arb('1.538')**2-1)*arb('12.217')
print('Z2',Z2.str(8))
for b in [260,294]: print('b',b,'Ymax/(1-Z1)^2(1-eta)',(1/(4*Z2*b)).str(6),'need (1-Z1)^2(1-eta)/K_tr >=',(arb('3.3e-7')*4*Z2*b).str(5))

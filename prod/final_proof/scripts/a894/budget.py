"""two-mode NK budget.  h = h0 + a U + g,  h0 = -A F (|h0|_X(l1) <= Y),  a = <w,q>, g = A(q - <w,q>w), |q-<w,q>w| <= b,  q = -Q(h).
Each bilinear piece: |P(u.grad v + ..)| pieces as omega x velocity.  Returns the largest Y for which a self-consistent (a,b) exists (monotone iteration)."""
CI=0.39894
SU,SW,QU,WQ=473.,556.,4.87e5,4.67e3                     # sup|U|, sup|om_U|, |U x om_U|, <w,U x om_U> at unit forcing
def ok(Y,a2,b2,s2,f1=1.):
    a=b=0.
    for _ in range(20000):
        lin=CI*Y*Y+a*(SU+SW)*Y+b*(CI*Y*b2+Y*s2)+a*b*(SU*b2+SW*a2)+s2*b2*b*b
        an,bn=lin+WQ*a*a,lin+QU*a*a
        if an>1 or bn>1: return None
        if abs(an-a)+abs(bn-b)<1e-14*(an+bn): return an,bn
        a,b=an,bn
    return None
def ymax(*p):
    lo,hi=0.,1.
    for _ in range(60):
        m=(lo+hi)/2
        if ok(m,*p): lo=m
        else: hi=m
    return lo
for nm,p in (('measured second mode (|u|,|om|,sup l1) = (826,157,337)',(826.,157.,337.)),('conservative: every component = 971',(971.,971.,CI*971*1.42))):
    y=ymax(*p);print('%s: Y_max = %.2e ; at Y=1.6e-4: %s'%(nm,y,ok(1.6e-4,*p)))
print('one-ball NK: Y_max = 1/(4 C |A|_l1) = %.2e'%(1/(4*CI*8451)))

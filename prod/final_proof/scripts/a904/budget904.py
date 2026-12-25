"""904: two-mode budget, all sizes in l1(harmonics) with the new k=0 norm.  fa = |<w,.>| on the l1 ball; g2 = l1->N gain of A_perp; dOm*d_t term included.
 oU=dOm of U at unit forcing, tU=sum 2k|U_k|; o2,t2 same for A_perp; o0,t0: per unit Y for h0."""
CI=.39894
def ok(Y,s,g2,fa,dt=True,QU=1.76e6,WQ=4.67e3,SU=1000.,SW=1040.,oU=37.2,tU=6700.,o2=12.,t2=2000.,o0=.01,t0=5.,lk=(0.,0.,0.)):
    d=1. if dt else 0.;SU,SW,QU,WQ=SU*s,SW*s,QU*s*s,WQ*s*s;oU,tU=oU*s,tU*s;a=b=0.
    for _ in range(20000):
        lin=CI*Y*Y+a*(SU+SW)*Y+2*CI*Y*g2*b+a*b*(SU+SW)*g2+CI*g2*g2*b*b
        lin+=d*(o0*Y*t0*Y+a*Y*(oU*t0+o0*tU)+b*Y*(o2*t0+o0*t2)+a*b*(oU*t2+o2*tU)+b*b*o2*t2)
        an=fa*lin+(WQ+d*fa*oU*tU)*a*a;bn=lin+(QU+d*oU*tU)*a*a
        an,bn=an+lk[0]*bn,(1+lk[1])*bn+lk[2]*an                       # leak of T: off-span -> U, off-span -> off-span, U -> off-span
        if an>1 or bn>1: return None
        if abs(an-a)+abs(bn-b)<1e-14*(an+bn): return an,bn
        a,b=an,bn
    return None
def ymax(**p):
    lo,hi=0.,1e-2
    for _ in range(50):
        m=(lo+hi)/2;lo,hi=(m,hi) if ok(m,**p) else (lo,m)
    return lo
for s in (1.,.73):
    for g2 in (978.,1100.,1500.): print('s=%.2f g2=%4.0f: no dt %.2e | with dt %.2e | with dt, fa=1 %.2e'%(s,g2,ymax(s=s,g2=g2,fa=.70,dt=False),ymax(s=s,g2=g2,fa=.70),ymax(s=s,g2=g2,fa=1.)))
print('with feedback leaks: off-span->U 0.12, off-span->off-span 0.15, U->off-span 0.5 (0.15*0.65*5168/g2)')
for g2 in (978.,1100.,1500.): print('s=0.73 g2=%4.0f fa=.70: %.2e'%(g2,ymax(s=.73,g2=g2,fa=.70,lk=(.12,.15,.5))))
print('905: measured leaks (0.03,0.33,0.3)')
for g2 in (978.,1100.,1500.): print('s=0.73 g2=%4.0f fa=.70: %.2e'%(g2,ymax(s=.73,g2=g2,fa=.70,lk=(.03,.33,.3))))

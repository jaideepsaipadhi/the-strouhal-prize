"""902: two-mode budget with l1-in-time and new k=0 norm products (modes_new.py).  s = factor on the slow gain from Gamma.  QR = N-size of the response A(Q(U)-<w,Q(U)>w) per a^2: None -> bounded by gain2*QU."""
CI=.39894
def ok(Y,s,g2,QU,QR=None,WQ=4.67e3,SU=1000.,SW=1040.):
    SU,SW,QU,WQ=SU*s,SW*s,QU*s*s,WQ*s*s;sg=CI*g2;a=b=0.
    for _ in range(20000):
        # h = h0 + aU + a^2 R + g ;  |R| <= QR (or put into b)
        r=0. if QR is None else QR*s*s*a*a;H=Y+r
        lin=CI*H*H+a*(SU+SW)*H+2*CI*H*g2*b+a*b*(SU+SW)*g2+CI*g2*g2*b*b
        an=lin+WQ*a*a;bn=lin+(QU*a*a if QR is None else 0.)
        if an>1 or bn>1: return None
        if abs(an-a)+abs(bn-b)<1e-14*(an+bn): return an,bn
        a,b=an,bn
    return None
def ymax(**p):
    lo,hi=0.,1e-2
    for _ in range(50):
        m=(lo+hi)/2;lo,hi=(m,hi) if ok(m,**p) else (lo,m)
    return lo
if __name__=='__main__':
    print('Y_max, QU=1.76e6 l1/new norm, against the old 4.87e5');
    for s in (1.,.73):
        for g2 in (745.,1380.):
            print('s=%.2f gain2=%5.0f : old-type QU %.2e | QU=1.76e6 %.2e | explicit response QR=1e7 %.2e, 1e8 %.2e, 3e8 %.2e'%(s,g2,ymax(s=s,g2=g2,QU=4.87e5),ymax(s=s,g2=g2,QU=1.76e6),*[ymax(s=s,g2=g2,QU=1.76e6,QR=q) for q in (1e7,1e8,3e8)]))

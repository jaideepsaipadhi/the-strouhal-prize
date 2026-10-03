# 298: Omega-class H^1 bound.  u = X(ik m): grad u^ = xi (x) P (ik/m_k) m^,  |P|<=1, so
#   ||grad u||_{L2(R2)} <= mu(k) ||grad m||_{L2(R2)},  mu(k) = |k| / min_xi |m_k(xi)|,  m_k = i(a+xi1) + nu|xi|^2, a=|k|Om.
# min_xi |m_k|^2 = min_x [(a+x)^2 + nu^2 x^4]   (xi2 = 0 is optimal since nu^2|xi|^4 >= nu^2 xi1^4).
# Rigorous arb branch-and-bound on x in [-2a, a] (outside: (a+x)^2 >= a^2 > value at x=-a, which is nu^2 a^4 < a^2 here).
from flint import arb, ctx
ctx.prec = 80
nu = arb(2)/65; M0 = arb(2490); lam = arb('0.4'); th = nu*lam*M0
def minm2(a):
    # lower bound of min over x in [-2a,0] of g(x) = (a+x)^2 + nu^2 x^4 ; x>0 or x<-2a give g >= a^2
    best_up = (nu**2*a**4)  # value at x=-a: upper bound on min
    stack = [(-2*a, arb(0))]; lb_glob = None
    while stack:
        lo, hi = stack.pop()
        X = arb((lo+hi)/2, ((hi-lo)/2).upper())
        g = (a+X)**2 + nu**2*X**4
        # interval lower bound: (a+x)^2 >= dist(-a,[lo,hi])^2, x^4 >= min|x|^4
        d = max(arb(0).upper(), (lo+a).lower() if (lo+a).lower() > 0 else 0, (-(hi+a)).lower() if (-(hi+a)).lower() > 0 else 0)
        xm = min(abs(lo.lower()), abs(hi.upper()))
        lbi = arb(d)**2 + nu**2*arb(xm)**4
        gm = (a+(lo+hi)/2)**2 + nu**2*((lo+hi)/2)**4
        if gm.upper() < best_up.upper(): best_up = arb(gm.upper())
        if lbi.lower() >= best_up.upper()*(1-1e-4) or (hi-lo).upper() < 1e-12:
            lb_glob = lbi if lb_glob is None or lbi.lower() < lb_glob.lower() else lb_glob
            continue
        m = (lo+hi)/2; stack += [(lo, m), (m, hi)]
    lb = min(lb_glob.lower(), (a*a).lower())
    return arb(lb), best_up
print('theta_O = %s' % th.str(6))
worst = arb(0)
for Om, tag in ((arb('0.4355'), 'Om_lo'), (arb('0.4375'), 'Om_hi')):
    print('--', tag, Om)
    for k in list(range(1, 21)):
        a = k*Om
        lb, ub = minm2(a)
        mu = arb((k/lb.sqrt()).upper())
        if mu.upper() > worst.upper(): worst = mu
        if k in (1, 2, 3, 5, 10, 20): print('  k=%2d  min|m| in [%.6f, %.6f]  mu(k) <= %.4f   (nu a^2 = %.6f)' % (k, float(lb.sqrt().lower()), float(ub.sqrt().upper()), float(mu.upper()), float((nu*a*a).mid())))
    # tail k>20: min|m| >= min(nu a^2/4, a/2)  (|x|>=a/2 => nu x^2 >= nu a^2/4 ; else |a+x|>=a/2)
    k = 21; a = k*Om
    tail = max((4/(nu*Om*Om*k)).upper(), (2/Om).upper())
    print('  k>=21: mu(k) <= max(4/(nu Om^2 k), 2/Om) <= %.4f (non-increasing in k)' % tail)
print('mu_Omega = sup_k mu(k) <= %s' % worst.str(8))
lamO = arb('0.4')
M = th*worst/lamO
print('slot constant with lam_Omega = 0.4: theta_O mu/lam_Omega = %s = %s M0' % (M.str(6), (M/M0).str(5)))

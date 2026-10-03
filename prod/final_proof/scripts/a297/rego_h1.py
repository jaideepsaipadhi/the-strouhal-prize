# 297 item 3: REG-O at H^1: arb bounds for the gradient slot theta_O*||grad u||_{L2(O)}, O = {20<=r<=50}.
# loc class (cost lam_O ||f||_{L2(O)}): symbol |xi|/|m|, m = i(a+xi1)+nu|xi|^2, a = |k| Omega (Leray |P|<=1).
# flux class (cost sup W^2|G|): symbol |xi|^2/|m| <= 1/nu for every k; ||G||_{L2(r>=rho0)} <= c_W sup W^2|G|.
# Omega class (cost sup W|m|): symbol |k||xi|/|m| ~ sqrt(2k/(nu Omega)) -- printed to show the k-growth.
from flint import arb, ctx
ctx.prec = 80
nu = arb(2)/65; M0 = arb(2490); lam = arb('0.4'); th = nu*lam*M0; Om = arb('0.4355'); pi = arb.pi()
def supg(a, num):   # rigorous upper bound of sup_rho num(rho)/min_dir|m|, monotone num; rho>=a branch handled by caller
    stack = [(arb(0), a)]; best = arb(0); n = 0
    while stack:
        lo, hi = stack.pop(); n += 1
        den = ((a-hi)**2 + nu**2*lo**4).sqrt()
        ub = num(hi)/den
        mid = (lo+hi)/2; lb = num(mid)/((a-mid)**2 + nu**2*mid**4).sqrt()
        if lb.lower() > best.lower(): best = arb(lb.lower())
        if ub.upper() <= (best*arb('1.0005')).upper() or (hi-lo).upper() < 1e-9:
            best = arb(max(best.upper(), min(ub.upper(), ub.upper()))) if ub.upper() > (best*arb('1.0005')).upper() else best
            continue
        stack += [(lo, mid), (mid, hi)]
    return arb((best*arb('1.0005')).upper())
print('theta_O =', th.str(6))
print('[loc, k>=1] s1(a) = sup|xi|/|m| (non-increasing in a, same proof as 290 (A)):')
for k in (1, 2, 3, 5, 8, 26):
    a = k*Om
    s1 = max(supg(a, lambda r: r).upper(), (1/(nu*a)).upper())   # rho>=a: rho/(nu rho^2) <= 1/(nu a)
    M = th*arb(s1)/lam
    print('  k=%2d a=%.4f s1<=%.4f  M_H1(k)=%.1f = %.4f M0' % (k, float(a.mid()), s1, float(M.upper()), float((M/M0).upper())))
c = 1/nu
low = (arb(1)/2*c.asinh() + c/2*((1+c*c).sqrt()-c))         # int_0^1 rho asinh(c/rho) drho
area = pi*(arb(50)**2-arb(20)**2)
C0 = 1/nu + area/(4*pi**2)*2*pi*low
print('[loc, k=0] C_H1(0) <= 1/nu + |O|(2pi)^-2 2pi int_0^1 rho asinh(1/(nu rho)) = %s ; M_H1(0) = %s = %s M0' % (C0.str(6), (th*C0/lam).str(6), (th*C0/lam/M0).str(5)))
cW = (2*pi).sqrt()*arb(41)**(-arb(1)/4)
print('[flux, all k] c_W = sqrt(2pi)(1+2*20)^(-1/4) = %s ; ||grad u||_L2 <= c_W/nu * n(G) = %s n(G) ; slot M_flux = theta_O c_W/nu = %s = %s M0'
      % (cW.str(6), (cW/nu).str(6), (th*cW/nu).str(6), (th*cW/nu/M0).str(5)))
print('[Omega class] sup_xi |k||xi|/|m| (per unit ||m||_L2):')
for k in (1, 4, 16, 64, 256):
    a = k*Om; s = max(supg(a, lambda r: k*r).upper(), (k/(nu*a)).upper())
    print('  k=%3d  %.3f   (sqrt(2k/(nu Om)) = %.3f)' % (k, s, float((2*k/(nu*Om)).sqrt().mid())))

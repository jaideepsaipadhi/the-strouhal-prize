# 273: RIGOROUS upper bounds (arb ball arithmetic, python-flint) for the 257 cell integrals
#   I1 = int w |grad Phi| |-c_x + nu Lap c|,  I2 = 2 nu int w |Hess Phi|_op |grad c|,  I3 = int w |grad Phi| c
# Phi = (a/pi) e^{a x} K0(a r), a = 1/(2 nu); cutoff c = A(z_x) B(z_y) (sin^2 ramps, same as cg257.cutoff);
# w = exp(beta (ay |z_y| + tau max(0, -z_x))).
# Method: polar boxes [r0,r1]x[t0,t1] on eps <= r <= Rm; on each box the integrand * r is enclosed in arb
# (cutoff pieces evaluated on the clipped sub-intervals and hulled), upper endpoint * dr * dt summed (upward).
# Inner disc r < eps: explicit majorants (see 273 doc sec 2.2). Everything outside the support rectangle is 0.
# usage: OMP_NUM_THREADS=1 python3 cg273_arb.py Lb hf rho fb fy beta ay tau NR NT
import sys, math
from flint import arb, ctx
ctx.prec = 64
nu = arb(2)/65; a = 1/(2*nu); PI = arb.pi()

def hull(u, v): return u if v is None else (v if u is None else arb.union(u, v))
def ramp(t):   # t interval inside [0,1]
    return (PI*t/2).sin()**2, PI/2*(PI*t).sin(), PI**2/2*(PI*t).cos()
def iv(lo, hi): return arb.union(arb(lo), arb(hi)) if lo != hi else arb(lo)

def Apart(xl, xh, Lb, hf, fb):
    """enclosures of A, A', A'' over x in [xl, xh] (floats, exact endpoints)"""
    rb = Lb*fb; res = [None, None, None]
    pieces = []
    if xl < -hf: pieces.append(('0', xl, min(xh, -hf)))
    if xh > -hf and xl < 0: pieces.append(('f', max(xl, -hf), min(xh, 0.0)))
    if xh > 0 and xl < Lb - rb: pieces.append(('1', max(xl, 0.0), min(xh, Lb - rb)))
    if xh > Lb - rb and xl < Lb: pieces.append(('b', max(xl, Lb - rb), min(xh, Lb)))
    if xh > Lb: pieces.append(('0', max(xl, Lb), xh))
    for kind, lo, hi in pieces:
        if kind == '0': v = (arb(0), arb(0), arb(0))
        elif kind == '1': v = (arb(1), arb(0), arb(0))
        elif kind == 'f':
            X = iv(lo, hi); g, g1, g2 = ramp((X + hf)/hf); v = (g, g1/hf, g2/hf**2)
        else:
            X = iv(lo, hi); g, g1, g2 = ramp((arb(Lb) - X)/rb); v = (g, -g1/rb, g2/rb**2)
        res = [hull(res[i], v[i]) for i in range(3)]
    return res

def Bpart(yl, yh, rho, fy):
    """enclosures of B, |B'|, B'' over |y| in [yl, yh] (0 <= yl)"""
    ry = rho*fy; res = [None, None, None]; pieces = []
    if yl < rho - ry: pieces.append(('1', yl, min(yh, rho - ry)))
    if yh > rho - ry and yl < rho: pieces.append(('r', max(yl, rho - ry), min(yh, rho)))
    if yh > rho: pieces.append(('0', max(yl, rho), yh))
    for kind, lo, hi in pieces:
        if kind == '0': v = (arb(0), arb(0), arb(0))
        elif kind == '1': v = (arb(1), arb(0), arb(0))
        else:
            Y = iv(lo, hi); g, g1, g2 = ramp((arb(rho) - Y)/ry); v = (g, g1/ry, g2/ry**2)
        res = [hull(res[i], v[i]) for i in range(3)]
    return res

def box(r0, r1, t0, t1, P):
    Lb, hf, rho, fb, fy, beta, ay, tau = P
    # float bounding box of the polar box (cos/sin monotone pieces handled by sampling extremes)
    R = iv(r0, r1); T = iv(t0, t1)
    X = R*T.cos(); Y = R*T.sin()
    xl, xh = float(X.lower().mid()) - 1e-15, float(X.upper().mid()) + 1e-15
    yl, yh = float(Y.lower().mid()) - 1e-15, float(Y.upper().mid()) + 1e-15
    if xl > Lb or xh < -hf: return None
    ayl = 0.0 if yl <= 0 <= yh else min(abs(yl), abs(yh)); ayh = max(abs(yl), abs(yh))
    if ayl > rho: return None
    A, Ax, Axx = Apart(max(xl, -hf - 1e-3), min(xh, Lb + 1e-3), Lb, hf, fb)
    B, By, Byy = Bpart(ayl, min(ayh, rho + 1e-3), rho, fy)
    c = A*B; cx = Ax*B; cy = A*By; lap = Axx*B + A*Byy
    # kernel: E = (a/pi) exp(-a r (1-cos t)), K scaled
    z = a*R
    E = a/PI*(-a*R*2*(T/2).sin()**2).exp()
    K0 = z.bessel_k(0, scaled=True); K1 = z.bessel_k(1, scaled=True)
    ct = T.cos(); st = T.sin()
    F1 = -a*K1; F2 = a*a*(K0 + K1/z)
    Px = E*(a*K0 + F1*ct); Py = E*F1*st
    Pxx = E*(a*a*K0 + 2*a*F1*ct + F2*ct*ct + F1*st*st/R)
    Pxy = E*(a*F1*st + F2*ct*st - F1*ct*st/R)
    Pyy = E*(F2*st*st + F1*ct*ct/R)
    U = lambda v: abs(v).upper()          # exact upper endpoint of |v|
    gP = (U(Px)**2 + U(Py)**2).sqrt()
    Hop = U((Pxx + Pyy)/2) + (U((Pxx - Pyy)/2)**2 + U(Pxy)**2).sqrt()
    wexp = beta*(ay*arb(ayh) + tau*max(0.0, -xl))
    w = arb(wexp).exp()
    dA = (arb(r1)**2 - arb(r0)**2)/2*(arb(t1) - arb(t0))   # exact polar area
    i1 = (w*gP*abs(-cx + nu*lap)).upper()*dA
    i2 = (2*nu*w*Hop*(U(cx)**2 + U(cy)**2).sqrt()).upper()*dA
    i3 = (w*gP*abs(c)).upper()*dA
    return i1.upper(), i2.upper(), i3.upper()

def inner(eps, P):
    """r < eps majorants (doc 273 sec 2.2): r|grad Phi| <= (a/pi) e^{z}(zK0 + zK1)... with z = a eps"""
    Lb, hf, rho, fb, fy, beta, ay, tau = P
    ze = a*eps
    w = (beta*(ay + tau)*arb(eps)).exp()
    # z K1(z) <= 1, z K0(z) <= z(1 + |log(z/2)|)  (z <= 0.1);  e^{-a(r-x)} <= 1
    zk = ze*(1 + abs((ze/2).log()))
    rgP = a/PI*(2 + zk)*ze.exp()              # >= r|grad Phi| (|Px|+|Py|; zK1 <= 1)
    r2H = a/PI*ze.exp()*4.2                    # >= r^2 |Hess Phi|_F (terms 2.1,2+2z,2+z^2K0; z<=1e-3)
    Cc = PI**2/(2*hf**2)                       # |grad c| <= Cc r near 0 (forward ramp end, y plateau)
    lapc = PI**2/(2*hf**2)
    I1 = 2*PI*arb(eps)*rgP*(Cc*eps + nu*lapc)*w
    I2 = 2*nu*2*PI*r2H*Cc*arb(eps)*w
    I3 = 2*PI*arb(eps)*rgP*w
    return I1.upper(), I2.upper(), I3.upper()

def run(Lb, hf, rho, fb, fy, beta, ay, tau, NR, NT, eps=1e-6, rs_=0.004, q=1.06, NT0=240):
    """r-grid: geometric (ratio q) on [eps, rs_] with NT0 angular panels; uniform NR panels on [rs_, Rm] with NT."""
    P = (Lb, hf, rho, fb, fy, beta, ay, tau)
    Rm = math.hypot(max(Lb, hf), rho) * 1.0001
    g = [eps]
    while g[-1]*q < rs_: g.append(g[-1]*q)
    g.append(rs_)
    u = [rs_ + (Rm - rs_)*i/NR for i in range(1, NR + 1)]
    S = list(inner(eps, P))
    for rsl, nt in ((g, NT0), ([rs_] + u, NT)):
        ts = [2*math.pi*j/nt for j in range(nt)] + [2*math.pi]
        for i in range(len(rsl) - 1):
            for j in range(nt):
                b = box(rsl[i], rsl[i+1], ts[j], ts[j+1], P)
                if b is None: continue
                for k in range(3): S[k] = S[k] + b[k]
    return [s.upper() for s in S]

if __name__ == '__main__':
    Lb, hf, rho, fb, fy, beta, ay, tau = map(float, sys.argv[1:9]); NR, NT = int(sys.argv[9]), int(sys.argv[10])
    I1, I2, I3 = run(Lb, hf, rho, fb, fy, beta, ay, tau, NR, NT)
    f = lambda x: float(x.mid()) + float(x.rad())
    i1, i2, i3 = f(I1), f(I2), f(I3)
    print('cell Lb %g hf %g rho %g fb %g fy %g beta %g ay %g tau %g NR %d NT %d' % (Lb, hf, rho, fb, fy, beta, ay, tau, NR, NT))
    print('UPPER  I1 %.5f  I2 %.5f  I3 %.5f' % (i1, i2, i3))
    for Om in (0.0, 0.5):
        for d in (0.0, 0.09, 0.155, 0.167, 0.2):
            den = 1 - d*i3
            print('  Om %.2f delta %.3f  T <= %.3f   S-coef <= %.4f' % (Om, d, (i1 + i2 + Om*i3)/den, i3/den))

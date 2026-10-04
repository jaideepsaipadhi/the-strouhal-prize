"""230: Pi_2-leakage of the E_{e->c} ring output z (supported in S2=[20,24]) under the stream partition.
Per mode m (Y_c = H^{-1}(D2) test space, D2=(1,R2), velocity Dirichlet at r=1; edge at R2: 'D' velocity Dirichlet (0F), 'N' free):
  Pi_2 z|_m = A_m(z) * grad^perp(chit2 * h_m),  h_0 = 1, h_m = r^{-m} e^{im th};  A_m(z) = <z, t_m>, t_m = grad^perp(phi_m e^{-im th}) on S2,
  phi_0 = log r/2pi, phi_m = (r^m - r^{-m})/(4 pi m).
  kappa_m = min ||grad v||, v in V(D2), v = t_m on S2  (=> |A_m| <= kappa_m ||z||_Yc)
  g_m     = ||grad^perp(chit2 h_m)||_{Y_c}   (m=0 exact via 1-D Green kernel; m>=1 upper bound ||chit2 h_m||_{L2(D2)}, 'D' edge)
  loc_m   = || compact representative ||_{L2}: m=0 ||chit2'||, m>=1 sqrt2 ||r^{-m} chit2'||   (Y_e local slot, times lambda_O)
  lc_m = kappa_m g_m (c-row factor), le_m = kappa_m loc_m (e-row factor / lambda_O).  mpmath, 30 digits, quadrature of closed forms."""
import mpmath as mp, sys
mp.mp.dps = 30
R2 = mp.mpf(100); a0, a1 = mp.mpf(20), mp.mpf(24); ra, rb = mp.mpf('28.9'), mp.mpf('34.7')
L = mp.log(rb/ra); pi = mp.pi
def s(t): return 0 if t <= 0 else (1 if t >= 1 else 3*t*t - 2*t**3)
def chit2(r): return s(mp.log(r/ra)/L)
def dchit2(r):
    t = mp.log(r/ra)/L
    return 0 if (t <= 0 or t >= 1) else (6*t - 6*t*t)/(r*L)
Q = lambda f, a, b: mp.quad(f, mp.linspace(a, b, 9))
# ---------- m = 0 (azimuthal fields v = V(r) e_th, ||grad v||^2 = 2pi int (V'^2 + V^2/r^2) r dr)
def kappa0(edge):
    # on S2: V = 1/(2 pi r); inner (1,20): V = A(r - 1/r); outer: D: B(r - R2^2/r) ; N: B(r + R2^2/r)
    E_S = 2*pi*Q(lambda r: (2/(4*pi**2*r**4))*r, a0, a1)
    A = (1/(2*pi*a0))/(a0 - 1/a0); Vin = lambda r: A*(r - 1/r); dVin = lambda r: A*(1 + 1/r**2)
    E_in = 2*pi*(a0*Vin(a0)*dVin(a0))           # boundary form of the E-L solution
    sg = -1 if edge == 'D' else 1
    B = (1/(2*pi*a1))/(a1 + sg*R2**2/a1); Vo = lambda r: B*(r + sg*R2**2/r); dVo = lambda r: B*(1 - sg*R2**2/r**2)
    E_out = 2*pi*(R2*Vo(R2)*dVo(R2) - a1*Vo(a1)*dVo(a1))
    return mp.sqrt(E_S + E_in + E_out)
def g0(edge):
    # exact dual norm of V -> 2pi int chit2' V r dr ; Green kernel of 2pi[-(rV')' + V/r]
    u1 = lambda r: r - 1/r
    if edge == 'D': u2 = lambda r: r - R2**2/r; W = -2*(R2**2 - 1)
    else:           u2 = lambda r: r + R2**2/r; W = -2*(R2**2 + 1)
    w = lambda r: 2*pi*r*dchit2(r)
    # G(r,s) = u1(min) u2(max) / (2 pi W)  (positive)
    I = Q(lambda r: w(r)*u2(r)*Q(lambda s_: w(s_)*u1(s_), ra, r) , ra, rb)   # r > s part
    return mp.sqrt(2*I/(2*pi*abs(W)))
loc0 = mp.sqrt(2*pi*Q(lambda r: dchit2(r)**2*r, ra, rb))
# ---------- m >= 1: stream fn eta(r) e^{-im th}, eta = eta' = 0 at 1 and R2 ('D'); ||grad v||^2 = 2pi int |Delta_m eta|^2 r dr
def basis(m):
    if m == 1: return [lambda r: r, lambda r: 1/r, lambda r: r**3, lambda r: r*mp.log(r)], \
                      [lambda r: 1, lambda r: -1/r**2, lambda r: 3*r**2, lambda r: mp.log(r) + 1], \
                      [lambda r: 0, lambda r: 0, lambda r: 8*r, lambda r: 2/r]
    return [lambda r: r**m, lambda r: r**-m, lambda r: r**(m+2), lambda r: r**(2-m)], \
           [lambda r: m*r**(m-1), lambda r: -m*r**(-m-1), lambda r: (m+2)*r**(m+1), lambda r: (2-m)*r**(1-m)], \
           [lambda r: 0, lambda r: 0, lambda r: 4*(m+1)*r**m, lambda r: 4*(1-m)*r**-m]
def ext_energy(m, a, b, va, da, vb, db):
    f, df, lf = basis(m)
    M = mp.matrix([[g(a) for g in f], [g(a) for g in df], [g(b) for g in f], [g(b) for g in df]])
    c = mp.lu_solve(M, mp.matrix([va, da, vb, db]))
    lap = lambda r: sum(c[i]*lf[i](r) for i in range(4))
    return 2*pi*Q(lambda r: lap(r)**2*r, a, b)
def kappa(m):
    phi = lambda r: (r**m - r**-m)/(4*pi*m); dphi = lambda r: (r**(m-1) + r**(-m-1))/(4*pi)
    return mp.sqrt(ext_energy(m, mp.mpf(1), a0, 0, 0, phi(a0), dphi(a0)) + ext_energy(m, a1, R2, phi(a1), dphi(a1), 0, 0))  # Delta_m phi = 0 on S2
def gm(m): return mp.sqrt(2*pi*(Q(lambda r: chit2(r)**2*r**(1-2*m), ra, rb) + Q(lambda r: r**(1-2*m), rb, R2)))
def locm(m): return mp.sqrt(2*2*pi*Q(lambda r: dchit2(r)**2*r**(1-2*m), ra, rb))
if __name__ == '__main__':
    print(f"L = log(rb/ra) = {mp.nstr(L,6)}; ||chit2'||_L2 = {mp.nstr(loc0,6)}")
    for e in ('D', 'N'):
        k0, G0 = kappa0(e), g0(e)
        print(f"m=0 edge {e}: kappa0 = {mp.nstr(k0,6)}  g0 = {mp.nstr(G0,6)}  lc0 = {mp.nstr(k0*G0,6)}  le0/lamO = {mp.nstr(k0*loc0,6)}")
    ms = [int(x) for x in sys.argv[1:]] or [1,2,3,4,5,6,8,10,15,20,30,40,60]
    for m in ms:
        if m > 40: continue
        mp.mp.dps = 30 + 3*m
        k, g, l = kappa(m), gm(m), locm(m)
        print(f"m={m:3d}: kappa = {mp.nstr(k,6)}  g = {mp.nstr(g,6)}  lc = {mp.nstr(k*g,6)}  le/lamO = {mp.nstr(k*l,6)}", flush=True)

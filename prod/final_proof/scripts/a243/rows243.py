# 243: a0^W / e / e_alpha rows for w_A on x >= R0 from group-A similarity rows (float/mpmath, IND).
# Rows (group-A norm): N0 = sup_tau ||phi||_w, N1 = sup_tau ||phi'||_w (2nd level), M2 = sup over unit tau-windows (int ||phi_tau||_w^2)^{1/2},
# sigma = sup_m W(m) ||g_A||_{L2(B_2(m))} (data). phi = nu^{1/2} x omega, eta = y/sqrt(nu x), phi odd (Fix(S)). Full-line norms.
import mpmath as mp, sys
mp.mp.dps = 30
nu = mp.mpf(2)/65; R0 = mp.mpf(200); lam0 = mp.mpf('0.98'); Rc = mp.mpf(6); c = lam0 + mp.mpf(3)/4
Fm = lambda t: ((t/2)*mp.sqrt(t*t-16*c) - 8*c*mp.log(t+mp.sqrt(t*t-16*c)))/4
FR = Fm(Rc)
def w(e):
    e = abs(e)
    return mp.e**(e*e/4) if e <= Rc else mp.e**(2*(e*e/8 - (Fm(e)-FR)))
gam = 4*c
def T(e):  # int_e^inf 1/w ; tail beyond E: w(z) >= w(E)(z/E)^gam (m' >= 2c/z)
    e = abs(e); E = max(4000, 4*e)
    pts = [p for p in [e, Rc, 20, 60, 200, 1000] if p >= e] + [E]
    return mp.quad(lambda z: 1/w(z), pts) + E/((gam-1)*w(E))
A = 2.19276  # deficit amplitude
def Wfac(x, e):   # W^2/x upper bound on half-plane: (1+r)(1+r-x)/x, r-x <= nu e^2/2
    t = nu*e*e/2
    return (1 + (1+t)/x)*(1+t)
grid = [mp.mpf(k)/20 for k in range(0, 1201)]
# (1) velocity row, BL part: W|u1| <= sqrt(Wfac) sqrt(T) N0/sqrt2
Ca1 = max(mp.sqrt(Wfac(R0, e)*T(e)/2) for e in grid)
# pointwise phi (Agmon, odd): |phi(e)|^2 <= N0 N1 / w(e)
P = max(mp.sqrt(Wfac(R0, e)/w(e)) for e in grid)
Ca2 = mp.sqrt(nu/R0)*P          # W|u2| <= Ca2 sqrt(N0 N1)  (+ source term int S_f, data row)
Ce = P/mp.sqrt(nu*R0)           # W|omega| <= Ce sqrt(N0 N1)
print('Ca1 %.5f  Ca2 %.5f  Ce %.5f  (argmax check P=%.4f)' % (Ca1, Ca2, Ce, P))
# (2) e_alpha via Morrey(p=4) + Ladyzhenskaya + local H^2 (Delta omega = (d_x omega - s)/nu)
CM = 4/(mp.pi*mp.sqrt(2))*(3*mp.pi)**0.75
def local(x0):
    xm, xp = x0-2, x0+2
    d = 2/mp.sqrt(nu*xm)
    best = None
    for e0 in grid:
        wm = w(max(abs(e0)-d, 0)); Wm2 = (xp + 1 + nu*(abs(e0)+d)**2/2)*(1+nu*(abs(e0)+d)**2/2)   # W^2 over B_2 (upper)
        emax = abs(e0)+d
        jac = mp.sqrt(nu*xp)   # dy = sqrt(nu x) d eta
        # local L2 on B_2 (x-extent 4) per unit row, times W:
        om  = mp.sqrt(Wm2 * 4*jac/(nu*xm**2) / wm)                         # * N0
        dy  = mp.sqrt(Wm2 * 4*jac/(nu**2*xm**3) / wm)                      # * N1
        dxM = mp.sqrt(Wm2 * xp*jac/(nu*xm**4) / wm)                        # * M2  (int dx = x dtau)
        dx1 = mp.sqrt(Wm2 * 4*jac/(nu*xm**4) / wm)*(emax/2)                # * N1
        dx0 = dy*0 + mp.sqrt(Wm2 * 4*jac/(nu*xm**4) / wm)                  # * N0
        yield_ = (e0, om, dy, dxM, dx1, dx0, Wm2)
        v = (om, dy, dxM, dx1, dx0)
        best = v if best is None else tuple(max(a_, b_) for a_, b_ in zip(best, v))
    return best
for x0 in [R0+mp.mpf('2.5'), 2*R0, 10*R0]:
    om, dy, dxM, dx1, dx0 = local(x0)
    uD = A/mp.sqrt(x0-2); gD = A/(2*nu*(x0-2)**1.5)   # sup|u_D|, sup|grad omega_D| (y-part, dominant)
    print('x0=%s: W||om|| %.4e N0 | W||d_y om|| %.4e N1 | W||d_x om|| %.4e M2 + %.4e N1 + %.4e N0 | sup u_D %.4f sup grad om_D %.4e'
          % (mp.nstr(x0,5), om, dy, dxM, dx1, dx0, uD, gD))
    # grad omega on B_2: G = dy N1 + dxM M2 + dx1 N1 + dx0 N0 ;  Delta omega: (1/nu)(dx-part + uD*G + gD*sqrt(4pi)*a/W + sigma)
    zeta1, zeta2 = mp.mpf('1.5'), mp.mpf('7.5')
    print('   coefficients: Morrey %.4f  2^-1/4 %.4f ; zeta |grad| %.1f |Lap| %.1f ; chi |grad| 3' % (CM, 2**-0.25, zeta1, zeta2))
    # numeric instance: rows per unit rho_A=N0 with ratio assumptions (lipk0 per-D ratios, as quoted): N1=1.63 N0, M2=3.97 N0, a from (1), sigma=s*N0
    for (r1, r2, sg) in [(1.63, 3.97, 0.0), (1.63, 3.97, 1.0), (3.0, 8.0, 1.0)]:
        N0 = 1; N1 = r1; M2 = r2
        a = Ca1*N0 + Ca2*mp.sqrt(N0*N1)
        G = dy*N1 + dxM*M2 + dx1*N1 + dx0*N0          # W ||grad omega||_{B_2}
        dxp = dxM*M2 + dx1*N1 + dx0*N0
        Lap = (dxp + uD*G + gD*mp.sqrt(4*mp.pi)*a + sg)/nu   # W ||Delta omega||_{B_2}
        H2 = Lap + 2*zeta1*G + zeta2*om*N0                   # W ||grad^2(zeta omega)||
        L4 = 2**-0.25*mp.sqrt(G*(3*G + H2))                  # W ||grad omega||_{L4(B_1/2)}
        ea = mp.mpf('1.4160')*CM*L4                          # min(W,W') <= c_{1/2} W(mid)
        e = Ce*mp.sqrt(N0*N1)
        gradF = 8.01*a + 4.71*e + 2.83*ea
        print('   N1/N0=%.2f M2/N0=%.2f sigma/N0=%.1f: a %.4f e %.4f | G %.4f dx %.4f Lap %.3f H2 %.3f L4 %.4f -> e_alpha %.4f | LemmaG sup W|grad w_A| <= %.4f ; /W(r>=200)=14.18 -> %.4f'
              % (r1, r2, sg, a, e, G, dxp, Lap, H2, L4, ea, gradF, gradF/14.18))

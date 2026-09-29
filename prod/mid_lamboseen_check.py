# mid_lamboseen: tiny float check (seconds) of the extra Oseen mode w* (not of single-valued Lamb form).
# w*_1 = e^{a x1} 2 K1(ar) sin(th), w*_2 = e^{a x1} (2K0(ar) - 2K1(ar) cos th), p = 0, nu = 1/(2a).
import mpmath as mp
mp.mp.dps = 30
def run(a, rhos):
    nu = 1/(2*a)
    def w(x, y):
        r = mp.sqrt(x*x+y*y); th = mp.atan2(y, x); E = mp.e**(a*x)
        return (E*2*mp.besselk(1,a*r)*mp.sin(th), E*(2*mp.besselk(0,a*r)-2*mp.besselk(1,a*r)*mp.cos(th)))
    h = mp.mpf('1e-6')
    def comp(i,x,y): return w(x,y)[i]
    def d(f,i,x,y,dx,dy): return (f(i,x+dx,y+dy)-f(i,x-dx,y-dy))/(2*h)
    x0, y0 = mp.mpf('1.3'), mp.mpf('0.7')
    div = d(comp,0,x0,y0,h,0)+d(comp,1,x0,y0,0,h)
    om = lambda x,y: (comp(1,x+h,y)-comp(1,x-h,y))/(2*h)-(comp(0,x,y+h)-comp(0,x,y-h))/(2*h)
    Lw = [nu*(comp(i,x0+1e-3,y0)+comp(i,x0-1e-3,y0)+comp(i,x0,y0+1e-3)+comp(i,x0,y0-1e-3)-4*comp(i,x0,y0))/mp.mpf('1e-6')
          - d(comp,i,x0,y0,h,0) for i in (0,1)]
    s = comp(1,x0,y0) - nu*om(x0,y0)
    print(f"a={a}: div={mp.nstr(div,3)} Lw={[mp.nstr(v,3) for v in Lw]} w2-nu*om={mp.nstr(s,3)}")
    for rho in rhos:
        C = mp.quad(lambda t: mp.e**(-2*a*rho*mp.cos(t))*(-w(rho*mp.cos(t),rho*mp.sin(t))[0]*mp.sin(t)
                    + w(rho*mp.cos(t),rho*mp.sin(t))[1]*mp.cos(t))*rho, [0, mp.pi/2, mp.pi, 3*mp.pi/2, 2*mp.pi])
        print(f"   rho={rho}: C_w = circ of e^(-2a x1) w* = {mp.nstr(C,12)}")
run(1, [1, 2, 4])
run(mp.mpf("12.5"), [])

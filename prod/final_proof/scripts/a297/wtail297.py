# 297 item 4: outer-tail (|eta|>R=7) w-symmetry correction of Lemma F2 (293), arb.  r8c weight lam0=0.98, R=7.
# cross = <L k_perp, G'>_w = <k_perp, L*_w G'>_w ; L*_w - L vanishes on the Gaussian core, so only eta>R contributes.
# On eta>R: r=m'=eta/4-s, s=sqrt(eta^2/16-c); L*_w G' = -4s G'' + (4s^2 - eta s - eta/(8s)) G'.   (half-line norms, r8c convention)
from flint import arb, acb, ctx
ctx.prec = 200
lam0 = arb('0.98'); c = lam0 + arb(3)/4; R = arb(7)
G  = lambda z: (-(z*z)/4).exp(); G1 = lambda z: -z/2*G(z); G2 = lambda z: (z*z/4 - arb(1)/2)*G(z)
Fm = lambda t: ((t/2)*(t*t - 16*c).sqrt() - 8*c*(t + (t*t - 16*c).sqrt()).log())/4
wex = lambda z: (2*(R*R/8 + (z*z - R*R)/8 - (Fm(z) - Fm(R)))).exp()
def integ(f, a, b): return acb.integral(lambda z, _: f(z), a, b, rel_tol=arb(2)**-40).real
def Ls(z):
    s = (z*z/16 - c).sqrt()
    return -4*s*G2(z) + (4*s*s - z*s - z/(8*s))*G1(z)
L = 40   # beyond R+L: integrand <= poly*e^{-eta^2/4}*w/E... bounded by e^{-(47)^2/4} ~ 1e-240; padded below
dp2 = integ(lambda z: Ls(z)**2*wex(z), R, R+L) + arb(0, arb(10)**-100)
dp = dp2.sqrt()
gw = (integ(lambda z: G1(z)**2*wex(z), arb(0)+0*R, R) if False else None)
# ||G'||_w half-line: core part with e^{eta^2/4}, tail with exact w
core = integ(lambda z: G1(z)**2*(z*z/4).exp(), arb(0), R); tail = integ(lambda z: G1(z)**2*wex(z), R, R+L)
nG1 = (core+tail).sqrt()
beta = arb('0.314864'); C0 = arb('1.421285'); g = arb(1)/arb('1.029972')   # 293: 1/g = 1.029972 (upper), so g lower
eps = beta*dp*C0/g
print("delta' = ||L*_w G'||_{w,eta>7} <=", dp.str(8))
print("||G'||_w (half line) =", nG1.str(8), " relative delta'/||G'|| =", (dp/nG1).str(6))
print("w<=e^{eta^2/4} on tail check (r<=eta/4 since s>=0): wex(8)/E(8) =", (wex(arb(8))/(arb(16)).exp()).str(6))
print("eps := beta*delta'*C0/g =", eps.str(8))
print("C0 factor 1/sqrt(1-eps) =", (1/(1-eps).sqrt()).str(10), "; rate factor 1-eps/(1-eps) =", (1-eps/(1-eps)).str(10))

# 359: arb (python-flint) certification of 356's G on the n=401, E=14 discretised operator, both signs.
# Certified (ball arithmetic, Cholesky positivity): mu_R(eps) <= t over eps-cells covering [0,eps0] (ball eps), c_S <= t.
# Route = 356 "crude" bound (uses Q_L <= 0 only, no FD Q_L): G = (1+eps0 cS)(1-eps0)^-1/2 exp(2 eps0 muR+/(1-eps0)).
# Tail |eta|>14: explicit perturbation bound delta_tail added (see 359_G_ARB.md sec 3). Run from scripts/: python3 a359/g359.py
import numpy as np, sys, time
from flint import arb, arb_mat, ctx
ctx.prec = 96; t0 = time.time()
nu = 2/65; n, E = 401, 14.0; NC = int(sys.argv[1]) if len(sys.argv) > 1 else 48
eta = np.linspace(-E, E, n); h = eta[1]-eta[0]; I = np.eye(n)
w = np.where(np.abs(eta) <= 6, np.exp(eta**2/4), np.exp(9.0)*(np.abs(eta)/6)**6.92)
D1 = (np.eye(n,k=1)-np.eye(n,k=-1))/(2*h); D2 = (np.eye(n,k=1)+np.eye(n,k=-1)-2*I)/h**2
L = D2 + np.diag(eta/2) @ D1 + I; L[0,:] = 0; L[-1,:] = 0
Cum = np.tril(np.ones((n,n)))*h; Cum -= 0.5*h*I; Cum[:,0] -= 0.5*h; Cum[0,0] = 0
F = Cum[-1:,:].repeat(n,0) - Cum; i0 = n//2; J = Cum - Cum[i0:i0+1,:].repeat(n,0)
G = np.exp(-eta**2/4); pD = eta*G/2; pDp = (G - eta**2*G/2)/2; c1 = -pD - eta*pDp/2
K = np.diag(pDp) @ J @ F; N = np.diag(G) - np.diag(c1) @ F + np.diag(pDp*eta/2) @ F
m = n//2; P = np.zeros((n,m))
for j in range(m): P[i0+1+j,j] = 1; P[i0-1-j,j] = -1
A_ = lambda M: arb_mat([[arb(float(x)) for x in r] for r in M])
La, Ka, Na, Ga, Ia, Pa = A_(L), A_(K), A_(N), A_(np.diag(G)), A_(I), A_(P)
Wd = A_(np.diag(w*h)); Mw = Pa.transpose()*Wd*Pa
def chol_pd(S):          # True iff every matrix in the ball S is positive definite (arb Cholesky, all pivots > 0)
    k = S.nrows(); a = [[S[i,j] for j in range(k)] for i in range(k)]
    for j in range(k):
        d = a[j][j] - sum((a[j][p]*a[j][p] for p in range(j)), arb(0))
        if not d > 0: return False
        d = d.sqrt(); a[j][j] = d
        for i in range(j+1, k):
            a[i][j] = (a[i][j] - sum((a[i][p]*a[j][p] for p in range(j)), arb(0)))/d; a[j][i] = a[i][j]
    return True
def certify_max(S, B, t0f):  # smallest t (from float guess upward) with t*B - S > 0
    t = t0f
    for _ in range(8):
        if chol_pd(B*arb(t) - S): return t
        t = t + max(abs(t)*0.01, 1e-3)
    raise RuntimeError('cert failed')
def ops(e, s):
    A = Ia + (Ga + Ka)*(s*e)
    Gen = A.solve(La + Na*(s*e))
    R = (Na - Ga*arb(0.25) - Ka*Gen)*s
    Sop = Ia - Ka*A.inv()*(s*e)
    return R, Sop - Ia
def fl(M): return np.array([[float(M[i,j].mid()) for j in range(M.ncols())] for i in range(M.nrows())])
Mwf = fl(Mw); Chf = np.linalg.cholesky(Mwf); Cif = np.linalg.inv(Chf)
eps0 = 1.47/(2*np.sqrt(np.pi*nu*200)); e0a = arb(1.47)/(2*(arb.pi()*arb(2)/65*200).sqrt())
swa = [arb(float(x)).sqrt() for x in w]
def wnorm(X, odd=False):   # rigorous ||X||_w <= sqrt(||Y||_1 ||Y||_inf), Y = W^1/2 X W^-1/2 (odd: inputs restricted, |odd basis| = sqrt2 h-scaled)
    if odd: X = X*Pa
    r, c = X.nrows(), X.ncols(); cs = [arb(0)]*c; rs = [arb(0)]*r
    for i in range(r):
        for j in range(c):
            jj = (i0+1+j) if odd else j
            v = abs(X[i,j]*swa[i]/swa[jj])
            if odd: v = v*arb(2).sqrt()
            rs[i] += v; cs[j] += v
    return (max(rs, key=lambda a: a.upper())*max(cs, key=lambda a: a.upper())).sqrt()
def wsq(f): return sum((arb(float(f[i]))**2*arb(float(w[i]*h)) for i in range(n)), arb(0)).sqrt()
tw = (2*(-arb(9)).exp()*arb(6)**arb('6.92')*arb(14)**arb('-5.92')/arb('5.92')).sqrt()
kap = wsq(c1) + wsq(eta*pDp/2) + 2*wsq(eta*pDp) + arb(0.25)
dtail = kap*tw/(1-e0a)
Knorm = wnorm(Ka)
print('== 359 arb cert, n %d E %g NC %d, eps0 %.5f | tail: tau_w %.3e kappa %.4f delta_tail %.3e | ||K||_w(1-inf) <= %.4f'
      % (n, E, NC, eps0, float(tw.upper()), float(kap.upper()), float(dtail.upper()), float(Knorm.upper())))
res = {}
for s in (-1, +1):
    hw = eps0/(2*NC); muR = -1e9
    for k in range(NC):
        ec = (2*k+1)*hw; e = arb(ec)
        A = Ia + (Ga + Ka)*(s*e); Ai = A.inv(); Gen = Ai*(La + Na*(s*e))
        R = (Na - Ga*arb(0.25) - Ka*Gen)*s
        B = Pa.transpose()*Wd*R*Pa; S = (B + B.transpose())*arb(0.5)
        g = np.max(np.linalg.eigvalsh(Cif@fl(S)@Cif.T)); t = certify_max(S, Mw, g + 1e-4 + 1e-4*abs(g))
        M2 = Na - (Ga + Ka)*Gen; Y = Ai*(Ga + Ka); Z = Ai*M2
        nKZ, nZ, nY = wnorm(Ka*Z, True), wnorm(Z, True), wnorm(Y)
        if k == 0: print("   norms KZ %.3f Z %.3f Y %.3f" % (float(nKZ.upper()), float(nZ.upper()), float(nY.upper())))
        de = arb(hw*1.000001); var = de*(nKZ + de*Knorm*nY/(1 - de*nY)*nZ)
        tc = t + float(var.upper()); muR = max(muR, tc)
        print('  s %+d eps %.4f+-%.4f: mu_R float %.5f node cert %.5f  var %.4f  cell <= %.5f  (%.0fs)'
              % (s, ec, hw, g, t, float(var.upper()), tc, time.time()-t0))
    A = Ia + (Ga + Ka)*(s*e0a); X = Ka*A.inv()*(s*e0a)
    H = Pa.transpose()*X.transpose()*Wd*X*Pa
    g = np.sqrt(max(np.linalg.eigvalsh(Cif@fl(H)@Cif.T))); t2 = certify_max(H, Mw, (g*1.001+1e-5)**2)
    cS = float((arb(t2).sqrt()/e0a).upper()) + float(dtail.upper())
    mu = muR + float(dtail.upper())
    Gc = (1+e0a*cS)/(1-e0a).sqrt()*(2*e0a*max(mu,0)/(1-e0a)).exp()
    res[s] = float(Gc.upper())
    print('s %+d: mu_R <= %.5f (incl tail), c_S <= %.5f  =>  G_cert <= %.5f' % (s, mu, cS, res[s]))
Pp = 1.006
for s, Gv in res.items():
    te = 0.188*Pp*Gv/1.00567; z1 = 0.0851 + 0.03645*(te - 0.188)
    print('s %+d: G %.4f  P*G %.4f  tau_eff %.4f  Z1 %.4f  (budget 0.1327, margin %.4f)' % (s, Gv, Pp*Gv, te, z1, 0.1327-z1))
print('done %.0fs' % (time.time()-t0))

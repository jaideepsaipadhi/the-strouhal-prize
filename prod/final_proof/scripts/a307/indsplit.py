# IND (float, H-weight Hermite Galerkin): value of the split bound for different choices of square-completed components
import numpy as np, itertools
from math import sqrt, pi
eps = 0.136488; g = 0.9709; kap = 1.26; cw = sqrt(1+1/g); iw = 1/sqrt(g)
x = np.linspace(-30, 30, 12001); dx = x[1]-x[0]; eta = sqrt(2)*x
NP = 41; MM = NP+6
ps = np.zeros((MM+3, x.size)); ps[0] = np.exp(-x*x/4)/(2*pi)**0.25; ps[1] = x*ps[0]
for n in range(1, MM+2): ps[n+1] = (x*ps[n]-sqrt(n)*ps[n-1])/sqrt(n+1)
b = 2**-0.25*ps*np.exp(-x*x/4)        # H-orthonormal, b_n ∝ phi_n
# phi_n = d^n G ∝ b_n ; d^{-1} b_n ∝ b_{n-1} with ratio ||phi_{n-1}||/||phi_n|| = sqrt(2/n) (sign from He recursion: phi_{n-1}' = phi_n)
Hw = np.exp(eta**2/4)
def ip(a, c): return (a*c*Hw).sum()*dx*sqrt(2)
G = np.exp(-eta**2/4); Gd = [G, -eta/2*G, (eta**2/4-.5)*G, (3*eta/4-eta**3/8)*G, (eta**4/16-3*eta**2/4+.75)*G]
nr = lambda n: np.sqrt(sqrt(2)*2.0**(-n)*np.prod(np.arange(1, n+1, dtype=float))*sqrt(2*pi))
def phi(n): return b[n]*nr(n)*(-1)**n       # sign so that phi_n = d^n G
assert abs(ip(phi(3), phi(3)) - nr(3)**2)/nr(3)**2 < 1e-6
d1 = np.gradient(phi(2), eta); assert np.abs(d1 - phi(3)).max() < 1e-3*np.abs(phi(3)).max()
F1t = {'psi': 3*Gd[1], 'P1': -Gd[2], 'P2': -Gd[3], 'fp': 2*Gd[2]-eta*Gd[1]-Gd[0], 'f0': -(4*Gd[1]+2*Gd[3]), 'f1': -(2*Gd[4]+Gd[2]), 'f2': 0*G}
K1t = {'psi': 3*Gd[1], 'P1': -Gd[2], 'P2': -Gd[3], 'fp': 2*Gd[2]-eta*Gd[1]-.5*Gd[0], 'f0': -(2.5*Gd[1]+2*Gd[3]), 'f1': -(2*Gd[4]-.5*Gd[2]), 'f2': .5*Gd[3]}
Gt = G/(1-eps*G)
def comps(n):
    lam = (n-1)/2
    return {'psi': phi(n), 'P1': phi(n-1), 'P2': phi(n-2), 'fp': -phi(n+1)/lam, 'f0': -phi(n)/lam, 'f1': -phi(n-1)/lam, 'f2': -phi(n-2)/lam}
IDX = list(range(3, NP+1, 2)); C = [comps(n) for n in IDX]
Gp = np.array([[ip(a['psi'], c['psi']) for c in C] for a in C])
def opn(cols):
    Mx = np.array([[ip(a, c) for c in cols] for a in cols]); return sqrt(max(np.linalg.eigvals(np.linalg.solve(Gp, Mx)).real))
Fh = lambda cc, S: sum((F1t[k] + eps*Gt*K1t[k])*cc[k] for k in S)
F = lambda cc: Gd[0]*cc['psi'] - Gd[2]*cc['P2'] + 2*Gd[1]*cc['fp'] - Gd[0]*cc['f0'] - (2*Gd[3]+Gd[1])*cc['f1']
cF = opn([F(cc) for cc in C])
allc = ['psi', 'P1', 'P2', 'fp', 'f0', 'f1', 'f2']
res = []
for r in range(1, 8):
    for S in itertools.combinations(allc, r):
        Rr = [k for k in allc if k not in S]
        cS = opn([Fh(cc, S)/np.sqrt(Gt) for cc in C])
        cR = opn([Fh(cc, Rr) for cc in C]) if Rr else 0
        a = eps/4*cS**2*kap**2/g + eps*cR*kap*iw*cw + eps*cF*kap/g
        res.append((a, S, cS, cR))
res.sort()
print('cF %.4f' % cF)
for a, S, cS, cR in res[:8]: print('%.4f  square %s  cS %.4f  cR %.4f' % (a, S, cS, cR))
print('all-square:', [r for r in res if len(r[1]) == 7][0][:1])
for S in [('psi',), ('psi','fp'), ('psi','fp','f0'), ('psi','f0'), ('psi','P1','fp','f1')]:
    print([ ('%.4f' % a, cS, cR) for a, SS, cS, cR in res if SS == S])

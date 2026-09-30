"""cA_dir_full.py -- item 9 check: Dirichlet-D2 c_A over the FULL D(A) (omega(R) free), vs 121's class omega(R)=0.
Per mode m: g in the EL space (exact minimiser), constraints g(1)=a, g(R)=b, int g r^{1+-m} dr = 0 (psi=psi_r=0 both walls).
pi Neumann-harmonic: pi'(1) = m a, pi'(R) = m b/R (common phase). gamma^2 = max eig E2^{-1} P2. mpmath, IND-exact."""
import mpmath as mp, sys
mp.mp.dps = 50
R = mp.mpf(sys.argv[1]) if len(sys.argv) > 1 else mp.mpf(100)
def basis(m):
    if m == 1:
        return [(lambda r: r, lambda r: 1), (lambda r: 1/r, lambda r: -1/r**2), (lambda r: r**3, lambda r: 3*r**2),
                (lambda r: r*mp.log(r), lambda r: mp.log(r) + 1)]
    ps = [m, -m, m + 2, 2 - m]
    return [((lambda p: (lambda r: r**p))(p), (lambda p: (lambda r: p*r**(p-1)))(p)) for p in ps]
def forms(m):
    B = basis(m); pts = [1] + [x for x in (2, 5, 20, 100, 1e3) if x < R] + [R]
    A = mp.matrix(4, 4)
    for j, (f, _) in enumerate(B):
        A[0, j] = f(mp.mpf(1)); A[1, j] = f(R)
        A[2, j] = mp.quad(lambda r: f(r)*r**(1+m), pts); A[3, j] = mp.quad(lambda r: f(r)*r**(1-m), pts)
    G = mp.matrix(4, 4)
    for i, (fi, di) in enumerate(B):
        for j, (fj, dj) in enumerate(B):
            G[i, j] = mp.quad(lambda r: (di(r)*dj(r) + m*m*fi(r)*fj(r)/r**2)*r, pts)
    Ai = A**-1; S = Ai[:, 0:2]                        # coefficients as linear map of (a, b)
    E2 = S.T*G*S
    # pi = al r^m + be r^-m ; pi'(1) = m(al - be) = m a ; pi'(R) = m(al R^{m-1} - be R^{-m-1}) = m b / R
    N = mp.matrix([[1, -1], [R**(m-1), -R**(-m-1)]]); T = N**-1 * mp.matrix([[1, 0], [0, 1/R]])
    Pm = mp.matrix([[m*(R**(2*m) - 1), 0], [0, m*(1 - R**(-2*m))]])   # energy of al r^m, be r^-m (cross terms 0)
    P2 = T.T*Pm*T
    ev = mp.eig(E2**-1 * P2)[0]
    g2 = max(mp.re(e) for e in ev)
    return g2, P2[0, 0]/E2[0, 0]
print(f"R2 = {R}:  m  gamma^2(full D(A))  c_A(full)   gamma^2(omega(R)=0)  c_A(121 class)")
for m in (1, 2, 3, 4, 6, 10):
    g2, g2a = forms(m)
    print(f"{m:3d}  {float(g2):.6f}  {float(1/mp.sqrt(1-g2)):9.3f}   {float(g2a):.6f}  {float(1/mp.sqrt(1-g2a)):9.3f}")

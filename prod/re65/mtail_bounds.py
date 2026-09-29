"""mtail_: closed-form Fourier coefficients/tails of (1-a cos phi)^-p, p=1,2,3 (exact identities).
c_m^(p) = coefficient of e^{i m phi}; beta=1/sqrt(1-a^2), rho=(1-sqrt(1-a^2))/a.
 p=1: beta rho^|m| ; p=2: beta^2 rho^|m| (|m|+beta) ; p=3: beta^3 rho^|m| (m^2+3beta|m|+3beta^2-1)/2
All c_m>0 so l1 norm = f(0) = (1-a)^-p.  Tail T_p(N)=sum_{|m|>N} c_m (closed form via S0,S1,S2)."""
import numpy as np
def S(n, r):  # sums_{m>=n} m^k r^m, k=0,1,2
    q = 1-r
    return (r**n/q, r**n*(n/q + r/q**2), r**n*(n*n/q + (2*n+1)*r/q**2 + 2*r*r/q**3))
def coef(m, a, p):
    b = 1/np.sqrt(1-a*a); r = (1-np.sqrt(1-a*a))/a; m = abs(m)
    return [b*r**m, b*b*r**m*(m+b), b**3*r**m*(m*m+3*b*m+3*b*b-1)/2][p-1]
def tail(N, a, p):
    b = 1/np.sqrt(1-a*a); r = (1-np.sqrt(1-a*a))/a; s0, s1, s2 = S(N+1, r)
    t = [b*s0, b*b*(s1+b*s0), b**3*(s2+3*b*s1+(3*b*b-1)*s0)/2][p-1]
    return 2*t
def reltail(N, a, p): return tail(N, a, p)*(1-a)**p
def Nmin(a, p, tol=1e-10):
    N = 0
    while reltail(N, a, p) > tol: N += 1
    return N
if __name__ == '__main__':
    # check vs FFT
    for a in (0.75, 0.9, 0.975):
        ph = 2*np.pi*np.arange(4096)/4096
        for p in (1, 2, 3):
            c = np.fft.fft((1-a*np.cos(ph))**-p).real/4096
            err = max(abs(c[m]-coef(m, a, p)) for m in range(40))
            print(f"check a={a} p={p} max coef err {err:.1e}  tail(20) {tail(20,a,p):.3e} vs fft {2*c[21:2048].sum():.3e}")
    print("a  rho  Nmin(p=1,2,3) for rel l1 tail<=1e-10 (half-bandwidth)")
    for a in (0.5, 0.75, 0.8, 0.85, 0.9, 0.925, 0.95, 0.975, 0.99):
        r = (1-np.sqrt(1-a*a))/a
        print(a, round(r, 4), [Nmin(a, p) for p in (1, 2, 3)])

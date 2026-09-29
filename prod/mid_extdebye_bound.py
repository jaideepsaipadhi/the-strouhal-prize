# mid-ext-debye: rigorous-by-formula bound of Debye remainder rho_I(m) for mu_m = beta K_m'(zeta)/K_m(zeta), zeta=beta R.
# Uses Hankel expansion K_n(zeta)=sqrt(pi/2zeta)e^{-zeta}(sum_{k<L} a_k(n)/zeta^k + R_L), with
# DLMF 10.40.10-11 (Olver Ch.7 s13): |R_L| <= 2|a_L(n)| |zeta|^-L exp(|n^2-1/4|/|zeta|), |ph zeta|<=pi/2, n real.
# and K_m' = (m/zeta)K_m - K_{m+1}. Seconds of mpmath; plain floats at mp.dps=40 (not interval) -> ESTIMATE of rounding, bound itself exact algebra.
import mpmath as mp
mp.mp.dps=40
nu=mp.mpf('0.04'); R=mp.mpf(25); Om=mp.mpf('0.3825')
def a(k,n):
    p=mp.mpf(1)
    for i in range(1,k+1): p*=(4*n*n-(2*i-1)**2)
    return p/(mp.factorial(k)*8**k)
def S_eps(n,zeta,L):
    S=sum(a(k,n)/zeta**k for k in range(L))
    eps=2*abs(a(L,n))/abs(zeta)**L*mp.e**(abs(n*n-mp.mpf(1)/4)/abs(zeta))
    return S,eps
L=12; M=24; worst={}
for j in range(0,6):
    beta=mp.sqrt(1/(4*nu**2)+1j*j*Om/nu); zeta=beta*R
    g0=-(1+1/(2*zeta)); g1=-1/(2*zeta**2)+1/(2*zeta**3); g2=1/(8*zeta**4)-1/(2*zeta**5)
    wr=0; wd=0; we=0
    for m in range(0,M+1):
        S0,e0=S_eps(m,zeta,L); S1,e1=S_eps(m+1,zeta,L)
        q=S1/S0; qerr=(e1+abs(q)*e0)/(abs(S0)-e0)
        muS=m/zeta-q                      # mu/beta, approx
        exact=beta*(mp.besselk(m,zeta,derivative=1) if False else -(mp.besselk(m-1,zeta)+mp.besselk(m+1,zeta))/2)/mp.besselk(m,zeta)/beta
        poly=g0+g1*m**2+g2*m**4
        rho=abs(muS-poly)+qerr            # rigorous bound on |rho_3(m)|/|beta|
        wr=max(wr,rho); we=max(we,qerr); wd=max(wd,abs(exact-muS))
    worst[j]=(rho,wr,we,wd)
    print(j, mp.nstr(zeta,8), 'max_m |rho_3|/|beta| <=',mp.nstr(wr,4),' |beta| rho<=',mp.nstr(abs(beta)*wr,4),' hankel err',mp.nstr(we,3),' check vs mpmath',mp.nstr(wd,3))

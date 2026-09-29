# rigorous upper bound for ||K6(t)||_1 at t=1 via interval upper sums + analytic tail (Lemma CB)
from mpmath import iv, mpf
iv.dps=20
def parts(k,t):
    L0=iv.sqrt(1+4*k*k); Lm=(1-L0)/2; E=iv.exp(Lm*t)
    m=Lm/L0*E; dL0=4*k/L0; dLm=-dL0/2
    dm=(dLm/L0-Lm*dL0/L0**2+Lm/L0*dLm*t)*E
    return m*m, dm*dm
def upper(t,K=40,N=4000):
    s1=s2=iv.mpf(0); h=iv.mpf(K)/N
    for i in range(N):
        a,b=parts(iv.mpf([mpf(i)*K/N,mpf(i+1)*K/N]),t); s1+=a*h; s2+=b*h
    # tail k>K: |m|<=1/2 e^{(1-2k)t/2}... use Λ- <= (1-2k)/2, |Λ-/Λ0|<=1/2, |dm|<= (2 + t) e^{Λ- t}
    import mpmath
    tail1=mpf(1)/4*mpmath.exp((1-2*K)*t)/(2*t); tail2=(2+t)**2*mpmath.exp((1-2*K)*t)/(2*t)
    return 2*(s1.b+tail1), 2*(s2.b+tail2)
import mpmath
a,b=upper(1)
r=iv.sqrt(iv.sqrt(iv.mpf(a)*iv.mpf(b))); print('rigorous ||K6(1)||_1 <=', r.b, ' (quadrature value 0.269)')

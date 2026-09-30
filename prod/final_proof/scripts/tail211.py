"""tail211.py -- doc 211 item 4 (m-tail): RIGOROUS (arb) m-uniform bound for the frozen ring-coupling constants, |m| >= M:
   N0(k,m) = ||C R_S||_{L2_sigma -> out}  <=  c_m + nu c2/|lam| + c1 sqrt(nu/(2|lam|)),   |lam| = Omega k,
   c_m = (b/m)(2 X1 + XL b/m),  c1 = 4 X1 + (2 X2 + 2 X1/a + XL) b/m,  c2 = 2 X2 + 2 X1/a + XL + X3 b/m,
   X1 >= |chi'|, X2 >= |chi''|, XL >= |Lap chi|, X3 >= |grad Lap chi|  (closed forms, 209 sec. 2e),  chi = smoothstep(log r) on [a, b].
Also y_S(k,m) <= N0(k,m) (core data subset of L2_sigma).  Every term is decreasing in m and in k.
usage: python3 tail211.py"""
from flint import arb
nu = arb(2)/65; Om = arb('0.4355')
def consts(a, b):
    a, b = arb(a), arb(b); L = (b/a).log()
    X1 = arb(3)/(2*a*L); X2 = (6/L + arb(3)/2)/(a*a*L); XL = arb(6)/(a*L)**2; X3 = (12/L + 12)/(a**3*L**2)
    return a, b, X1, X2, XL, X3
def N0tail(a_, b_, M, K):
    a, b, X1, X2, XL, X3 = consts(a_, b_); m = arb(M); lam = Om*K
    cm = (b/m)*(2*X1 + XL*b/m); c1 = 4*X1 + (2*X2 + 2*X1/a + XL)*b/m; c2 = 2*X2 + 2*X1/a + XL + X3*b/m
    return cm + nu*c2/lam + c1*(nu/(2*lam)).sqrt()
if __name__ == '__main__':
    for lab, a, b in (('core S1', 37, 50), ('ext S2', 20, 24)):
        for M in (12, 24, 50, 100, 200, 400, 800):
            print(lab, 'M =', M, ' N0tail(K=120) <=', N0tail(a, b, M, 120).upper().str(5, radius=False),
                  '  (K=160)', N0tail(a, b, M, 160).upper().str(5, radius=False))

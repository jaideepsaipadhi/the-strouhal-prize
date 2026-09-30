# Uniform (all z in the disc) per-mode bound  |b_n(z)| <= B_n,
#  B_n = (c_e/2pi) ∫_0^∞ ds x^{-1} nu^{-1/2} (R0/x)^{(n-1)/2} e^{beta}K0(beta),  beta = s^2/(16 nu x),  x = R0+s
#  c_e = 2^{-1/2} * 1.086435 * pi^{-1/4}  (Cramer)  ;  |e_n(eta)| <= c_e e^{-eta^2/8}
# derivation: |K(z-z')| <= 1/|z-z'|, |z-z'|^2 >= s^2 + y'^2 after Hardy-Littlewood rearrangement (see 213 §2).
import mpmath as mp, sys
mp.mp.dps=20
nu=mp.mpf(2)/65; R0=mp.mpf(200); ce=mp.mpf(1.086435)/mp.sqrt(2)/mp.pi**0.25
def B(n):
    f=lambda s: (R0/(R0+s))**((n-1)/mp.mpf(2))/(R0+s)*mp.besselk(0,s*s/(16*nu*(R0+s)))*mp.exp(s*s/(16*nu*(R0+s)))
    pts=[0,mp.mpf('1e-6'),mp.mpf('1e-3'),mp.mpf('0.1'),1,10,100,1000,10000,mp.inf]
    return ce/(2*mp.pi)/mp.sqrt(nu)*mp.quad(f,pts)
if __name__=='__main__':
    for n in [1,3,11,41,81,121,241,481,961,1921,3841,7681,15361]:
        print(n, mp.nstr(B(n),6),flush=True)

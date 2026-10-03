"""381 — rigorous strip constant A (arb).  A = sqrt(Fb^2 + Hb^2),  Hb >= sup|Hilbert f|/G.
Usage: python3 strip_a.py FB [delta] [rho] [R]
Kernel facts (ASM_N57V §1): H = [[-q, p-Φ],[p, q]], (p,q) = ∇E + ν∇Φ  =>
  |H| <= |∇E| + ν|∇Φ| + |Φ|,   |∂_e H| <= |∇²E| + ν|∇²Φ| + |∇Φ|.
  Φ = (2πν)^-1 e^{a z1} K0(a r),  e^{a z1} K_n(a r) = e^{-a d} κ_n(r),  κ_n(r) = e^{a r} K_n(a r)  (decreasing in r).
  ν|∇²Φ| <= (1/2π) e^{-ad} [2a²κ0 + 2a²κ1 + aκ1/r],   |∇Φ| <= (a/2πν) e^{-ad}(κ0+κ1).
Bessel inequalities used: K0 <= K_{1/2} = sqrt(π/2x)e^{-x};  x K1(x) <= 1.
Weight: w = W^-2 = 1/((1+|y|)(1+|y|-y1)) <= min(1/2, 1/|z|), since |y| >= max(1, |z|-1), z = ξ - y, |ξ| = 1.
Angular integral (exact): ∫_0^{2π} e^{-a r(1-cos α)} dα = 2π j(r),  j(r) = e^{-ar} I0(ar)  (decreasing).
"""
import sys
from flint import arb, ctx
ctx.prec = 512
PI = arb.pi(); nu = arb(2)/65; a = 1/(2*nu)
Fb = arb(sys.argv[1]); dl = arb(sys.argv[2] if len(sys.argv) > 2 else '0.02')
rho = arb(sys.argv[3] if len(sys.argv) > 3 else '0.2'); R = arb(sys.argv[4] if len(sys.argv) > 4 else '300')
s2 = 2*dl                               # Lemma A needs the modulus on [0, 2δ]; chord d <= s <= 2δ =: d1
d1 = s2
assert float((rho/2 - d1*arb(2.7182818)).upper()) > 0      # d log(ρ/2d) increasing on d <= d1 (d1 < ρ/(2e))
def k0(r): return (PI/(2*a*r)).sqrt()                   # κ0 <= sqrt(π/2x)  (K0 <= K_1/2)
def k1(r): return (PI/(2*a*r)).sqrt()*(1 + 1/(a*r))      # κ1 <= sqrt(π/2x)(1+1/x)  (K1 <= K_3/2)
def j(r):  return (a*r).bessel_i(0)*(-(a*r)).exp()

# near part:  ∫_{|z|<D} k0-majorant,  D = 3d  (two discs, w <= 1/2)
def near(D): return D + D*(a*D).exp() + (a + 1/nu)*(PI/(2*a)).sqrt()*arb(2)/3*D**arb(1.5)
# middle part: 2d <= |z| <= ρ, w <= 1/2, e^{-ad'} <= 1, |z'| >= r - d >= r/2:  sup_{s<=ρ} s² |∇H|(s) <= C2
rc = rho + d1                           # |z'| <= ρ + d
C2 = 1/(2*PI) + (1/(2*PI))*(2*a*a*rc**arb(1.5)*(PI/(2*a)).sqrt() + 2*a*rc*(a*rc).exp() + (a*rc).exp()) \
     + (a/(2*PI*nu))*(rc**arb(1.5)*(PI/(2*a)).sqrt() + rc*(a*rc).exp()/a)
#   ∫_{2d}^{ρ} d * (1/2) * C2/(r/2)² * 2π r dr = 4π C2 d log(ρ/2d)
# far part: |z| >= ρ, evaluate decreasing radial factors at r/2, wake shift e^{2 a d1}
def wb(s): return (1/(2*PI))*(2*a*a*k0(s) + 2*a*a*k1(s) + a*k1(s)/s) + (a/(2*PI*nu))*(k0(s) + k1(s))
Cfar = arb(0); r = rho; q = arb('1.01'); E2 = (2*a*d1).exp()
while float(r.lower()) < float((R+1).upper()):
    rn = r*q
    if float(rn.lower()) > float((R+1).upper()): rn = R+1
    dec = (2*PI)/(2*PI*(r/2)**2) + E2*2*PI*j(r)*wb(r/2)          # decreasing factors at left end
    inc = rn/2 if float((rn/2).upper()) <= 1 else arb(1)       # r*min(1/2,1/r) = min(r/2,1), increasing, at right end
    Cfar += dec*inc*(rn - r)
    r = rn
# modulus of f:  ω(s) <= G [ s Fb + near(3s) + s Cfar + 4π C2 s log(ρ/2s) ]   (increasing in s on (0, d1])
# Lemma A (corrected): |Hf| <= (1/π) ∫_0^{2δ} ω(s)/s ds + (2/π) F log(1/sin(δ/2))
D = 3*d1
# ∫_0^{d1} near(3s)/s ds <= ∫ (3 + 3e^{3as}) ds + c ∫ s^{1/2} ds  <= d1(3 + 3e^{a D}) + c (2/3) d1^{3/2}
I_near = d1*(3 + 3*(a*D).exp()) + (a + 1/nu)*(PI/(2*a)).sqrt()*arb(2)/3*arb(3)**arb(1.5)*(arb(2)/3)*d1**arb(1.5)
I_lin = d1*(Fb + Cfar)
I_log = 4*PI*C2*d1*((rho/(2*d1)).log() + 1)                      # ∫_0^{d1} log(ρ/2s) ds = d1(log(ρ/2d1)+1)
Hb = (I_near + I_lin + I_log)/PI + (2/PI)*Fb*(1/(dl/2).sin()).log()
A = (Fb**2 + Hb**2).sqrt()
print('delta', dl, 'rho', rho, 'C2', C2.upper(), 'Cfar', Cfar.upper())
print('pieces/π: near', (I_near/PI).upper(), 'lin', (I_lin/PI).upper(), 'log', (I_log/PI).upper(), 'tail', ((2/PI)*Fb*(1/(dl/2).sin()).log()).upper())
print('Hb <=', Hb.upper(), '  A <=', A.upper())

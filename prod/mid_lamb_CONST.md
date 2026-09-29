# MID_LAMB — whole-plane constant C_Lamb for the Lamb/velocity-flux row (mid_lamb_, round 1, awaiting referee)
Closes mid_k0bud §4 "MISSING C_T" (renamed C_Lamb per referee E1/E2). Pure mathematics; the only computation is
mid_lamb_consts.py (<1 s, float evaluation of the closed forms below; no grid, no quadrature). No MORNING_RUNS entry.

## Setting (same as mid_k0grad)
nu=0.04, a=1/(2nu)=12.5, b=a/4, d(z)=|z|-z1, W(x)^2=(1+|x|)(1+d(x)), rho=|x|>=R=200, whole plane, no cylinder.
Phi=(a/pi)e^{a z1}K0(a|z|) (fund. sol. of d1-nu Delta), Psi^ = -Phi^/|xi|^2, so d1 Psi = h + nu Phi, h=(1/2pi)log|z|, Delta Psi = Phi.
Row: omega = Phi * curl div T, -Delta psi = omega, v = grad^perp psi. Then v_k = sum eps_{jl} (d_k d_l d_m Psi) * T_jm, so
|v(x)| <= int |K(z)| |T(x-z)| dz with |K| := |grad^3 Psi|_F (Frobenius norm >= operator norm matrices->vectors).

## Theorem [PROVED]  sup_{|x|>=200} W|v| <= C_Lamb sup_{R^2} W^2|T|,  C_Lamb = 800  (bound 793.8, see table).
No counterexample exists at this weight: the extra derivative turns the Laplace (net-force) tail of mid_k0grad §0
(|z|^-1) into |z|^-2, which is integrable against W^-2 in both directions (lateral W~rho, wake W~sqrt rho).

### 1. Kernel
Components with an index 1: d_1 d_p d_q Psi = h_pq + nu Phi_pq; the (2,2,2) one: d2 Phi - h_12 - nu Phi_12.
Hence |K| <= |A|+|B|+|C| with
- Laplace |A| = sqrt(h11^2+4h12^2+3h22^2) = 2 sqrt(h11^2+h12^2) = 1/(pi|z|^2)  (h22=-h11).
- |B| <= 2 nu |D^2Phi|_F <= 2 sqrt2 nu ||D^2Phi|| <= c2 e^{-ad/2}|z|^{-3/2}, c2 = 2sqrt2 nu C2.
  C2 from the mid_k0grad §1 hand formula with zeta0 = a|z| >= 1: M(1)=16.776, C2=236.0 -> c2=26.70.
  (For |z|>=100, C2=81.57 reuse gives c2=9.23; not used below — a free improvement.)
- |C| = |d2 Phi| = (a^2/pi)|sin th| e^{-ad} kappa1(zeta), |sin|<=sqrt(2ad/zeta), sqrt t e^{-t/2}<=e^{-1/2},
  kappa1<=sqrt(pi/2zeta)+1/zeta  =>  |C| <= c1 e^{-ad/2}|z|^{-1}, c1=(a/pi)sqrt(2/e)(sqrt(pi/2)+1)=7.690 (zeta>=1).
Near kernel |z|<r0=1/a: in w=az, |K| <= (a^2/pi)(|D^2 f|_F + |d2 g|), g=e^{w1}K0(|w|), f=log|w|+g.
With K0=-(ln(r/2)+gamma)I0+Q (A&S 9.6.13) and E=e^{w1}I0=(1/2pi)int e^{w.(e1+n)}dphi: f = (1-E)ln r + S,
S=(ln2-gamma)E+e^{w1}Q; |grad E|<=2e^{2r}, |D^2E|<=4e^{2r}, |1-E|<=2r e^{2r}; Q=G(r^2), G'(1)<=0.30, G''(1)<=0.052.
|D^2 f| <= e^2[4|ln r| + (4+2sqrt2)/r] + 10.31, |d2 g| <= e K1(r) <= e/r (rK1<=1). Integrating over |w|<1:
N_near := int_{|z|<r0}|K| <= (1/pi)[e^2(2pi+(4+2sqrt2)2pi) + 10.31pi + 2pi e] = 131.4. (Crude; enters only /W(x).)

### 2. Weight facts
(W1) d is subadditive and 2-Lipschitz; so 1+d(x) <= (1+d(y))(1+d(z)) and 1+d(x) <= 1+d(y)+2|z| (x=y+z).
(W2) sqrt(1+s) e^{-as/4} <= 1 (a>=2): W(x)W(y)^-2 e^{-ad(z)/2} <= sqrt(1+rho)(1+|y|)^-1(1+d(y))^-1/2 e^{-b d(z)}.
(W3) circle integrals: int_{|y|=r}(1+d)^-1 = 2pi r/sqrt(1+2r) <= pi sqrt(2r); int_{|y|<L}W^-2 <= 2pi sqrt(2L);
     int_0^{2pi} e^{-br(1-cos th)}dth <= pi^{3/2}/sqrt(2br).

### 3. Pieces (each majorant is decreasing in rho on [200,inf) except (II2a), whose sup is <= 8+2.012)
| piece | bound | value at 200 |
|---|---|---|
| I near, |z|<r0: ratio W(x)^2/W(y)^2 <= 1.0004*(1+2r0) | N_near*1.1605/sqrt(1+rho) | 10.76 |
| II Laplace, |z|>rho/2 (|y|<=2rho and |y|>2rho) | (16+4/3) rho^-3/2 sqrt2(1+rho) | 1.74 |
| II Laplace, r0<=|z|<=rho/2 via (W1), d(y)>=0 | (2/sqrt(1+rho))(2 ln(a rho/2)+4 sqrt rho) | 9.99 (sup 10.02) |
| III wake, |y|>=rho/2, dyadic shells, (1+d(y))^-1/2<=1 | (1+1/rho)(1+rho)^-1/2 pi^{3/2}[c1 sqrt(2rho/b) S1 + c2 (2b)^-1/2 S2] | 432.0 |
| III wake, |y|<rho/2 (|z| in [rho/2,3rho/2]) | sqrt(1+rho)(2c1/rho + c2 (2/rho)^{3/2}) A | 339.2 |
S1=sum_j 2^{1-j}sqrt(1+2^j)=8.160, S2=sum_j 2^{1-j}ln((1+2^j)rho/r0)=36.01 (shell j: 2^{j-1}rho<=|y|<2^j rho, sqrt(1+rho)/(1+|y|)<=2^{1-j}(1+1/rho)/sqrt(1+rho)).
A bounds int_{|y|<rho/2}(1+|y|)^-1(1+d(y))^-1/2 e^{-bd(x-y)}dy: d(z)>=z2^2/(2|z|)>=z2^2/(3rho) gives a Gaussian in y2 of
variance scale 3rho/b; the y1-integral m(s) (s=|y2|) is <= 6.13 + ln+((1+rho/2)/(1+s^2/4)) [y1<=0: d>=|y| gives 3(1+s)^-1/2;
y1>0: d>=s^2/(2|y|), split at y1=s, s^2/4]; hence A <= 6.13 sqrt(3 pi rho/b) + 8 sqrt(1+rho/2) = 231.0.
Total <= 10.76+1.74+10.02+432.0+339.2 = 793.8 -> **C_Lamb(200) = 800.**
Directions: lateral (x=(0,rho)) is dominated by II and the |y|<rho/2 wake piece; the wake direction (x=(rho,0))
by III (sources along the upstream wake). Both are covered uniformly; the heuristic check (sources on the wake
axis with T=sgn(y2)W^-2) gives W|v|=O(1), no log — consistent.

## Verified vs estimated
- PROVED by hand: kernel identities, all piece bounds, N_near; float evaluation of the closed forms (mid_lamb_consts.py).
- Looseness: dropping (1+d(y))^-1/2 in III(|y|>=rho/2) and using c2(zeta>=1) everywhere; true C_Lamb likely ~1e2 [ESTIMATE].
- Consequence (mid_k0bud §5, referee E2): C_Lamb = 800 < ~7e3, so the "closes at 1e-10" branch is no longer
  blocked by C_Lamb; E3 (||A|| and quadratic Lipschitz factors) still open.
- Scope: whole-plane model, no cylinder, sup of W^2|T| over R^2; the Lamb data T must be supplied on all of R^2.

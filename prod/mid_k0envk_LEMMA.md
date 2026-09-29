# mid-k0env-sup-kne0 (prefix mid_k0envk_): sup-W constant of the K_0 envelope for k != 0
Setting (mid_extdebyenorm §1, mid_cylcorrk2): nu=0.04, a=1/(2nu)=12.5, R=25, z=aR=312.5, beta_k=sqrt(1+4i nu k Omega)/(2nu),
zeta_k=beta_k R, X_k=|zeta_k|, phi_k=arg beta_k, W^2=(1+r)(1+d), d=r-x_1. Hypothesis: 0<=Omega<=0.40, |k|<=5.
Uniform: X_k >= X0=312.5, |phi_k| <= phi0 = ½atan(4nu·5·0.40)=½atan(0.32)=0.154851.
(Typo in mid_cylcorrk2_LEMMA.md: it writes "½atan(0.8)"; the value 0.154851 = ½atan(0.32) is the correct one.)

## Lemma HE (PROVED). For r >= R and every theta:
  W(x) e^{a x_1 - z} |K_0(beta_k r)|/|K_0(zeta_k)| <= C_E := sqrt(1+R)/c_0,   c_0 := cos(phi0/2)(1+1/(4X0))^{-1/2}.
Consequently, for omega_k = e^{a x_1 - z} Σ_{|m|<=24} α_{k,m} K_m(beta_k r)/K_m(zeta_k) e^{imθ} (I1 coordinates):
  sup_{r>=R} W|omega_k| <= C_HK·C_E·‖α_k‖_ℓ¹,   C_HK = 1.064 (Lemma HK', accepted).
Numbers: c_0 = 0.996606, C_E = 5.11639 (<= 5.117), C_HK·C_E = 5.44384 (<= 5.444). (k=0 Lemma H: 5.10106.)

Proof. K_0(ζ)=sqrt(π/2ζ)e^{-ζ}F_0(ζ), Re ζ>0 (DLMF 10.32.8, as in mid_cylcorrk).
(i) Numerator: |F_0(beta_k r)| <= 1 (|w|>=1), so |K_0(beta_k r)| <= sqrt(π/(2|beta_k| r)) e^{-b r}, b := Re beta_k.
(ii) Denominator: |F_0(zeta_k)| >= Re F_0 >= cos(phi_k/2)(1+1/(4X_k))^{-1/2} >= c_0 (accepted bound; monotone in |phi|, X).
    So |K_0(zeta_k)| >= c_0 sqrt(π/(2|beta_k| R)) e^{-bR}.
(iii) Ratio: e^{a x_1 - aR}|K_0(beta r)|/|K_0(zeta)| <= c_0^{-1} sqrt(R/r) e^{-a(r-x_1)} e^{-(b-a)(r-R)}.
    b >= a since Re sqrt(1+iy) = sqrt((sqrt(1+y²)+1)/2) >= 1, and r>=R: last factor <= 1.
(iv) W·(...) <= c_0^{-1} sqrt((1+r)R/r) · sqrt(1+d)e^{-ad}. (1+r)R/r is decreasing in r, = 1+R at r=R.
    sqrt(1+d)e^{-ad} is decreasing for d>=0 since 1/(2(1+d)) < a. Max 1 at d=0. Hence <= sqrt(1+R)/c_0.
(v) Envelope: |K_m(beta r)/K_m(zeta)| <= C_HK |K_0(beta r)/K_0(zeta)| for 1<=|m|<=24 (HK'); m=0 trivially factor 1. Sum over m. ∎
Remarks: at k=0, c_0=(1+1/(4aR))^{-1/2} >= 1-1/(8aR), so this reproduces Lemma H (slightly sharper). The bound is attained
asymptotically near (R,0) up to 1/c_0: float sanity (mid_k0envk_consts.py, not proof) gives grid sup 5.0990 = sqrt(26) for k=1,5, Omega=0.1,0.4.
Status: analytic proof complete; constants are mpmath closed-form evaluations (margin 6e-4 relative after rounding up), not Arb.
Depends on: Omega in [0,0.40] certified (OPEN elsewhere); |k|<=5, |m|<=24. Not covered: gradient rows (W^2|grad omega_k|), |k|>5.
No MORNING_RUNS entry.

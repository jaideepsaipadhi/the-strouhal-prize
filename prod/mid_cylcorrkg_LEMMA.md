# mid-cylcorrk-grad: gradient rows of Lemma HK (k≠0, complex argument)
Setting as mid_cylcorrk2_LEMMA.md: ν=0.04, R=25, β_k=√(1+4iνkΩ)/(2ν), ζ=β_kR, s=r/R≥1, |k|≤5, 0≤Ω≤0.40, now 0≤|m|≤25.
X=|ζ| ∈ [X0,X1], X0=312.5, X1=X0(1+0.64²)^{1/4}=320.210; x:=1/(2X) ∈ [x1,x0]; |φ|≤φ0=½atan(0.32)=0.154851.
Envelope: E(r):=|K_0(β_kr)|/|K_0(ζ)|. Notation p_j=j−½, n_j=j+½, F_j from K_j(ζ)=√(π/2ζ)e^{−ζ}F_j(ζ), F_j=E(1+U/2ζ)^{p_j}, U~Γ(n_j).

## Lemma HKG (PROVED). For r≥R, |m|≤25, |k|≤5, Ω∈[0,0.40]:
  |∂_r K_m(β_kr)|/|K_m(ζ)| = |β_k||K_m'(β_kr)|/|K_m(ζ)| ≤ C_D(m)·|β_k|·E(r),
  |m||K_m(β_kr)|/(r|K_m(ζ)|) ≤ C_A(m)·|β_k|·E(r),
hence |∇(K_m(β_kr)e^{imθ})|/|K_m(ζ)| ≤ G(m)|β_k|E(r), G=√(C_D²+C_A²), with
  max_{|m|≤25} C_D = 1.1024, max C_A = 0.0878, **G_max = 1.1059 (m=25); ≤1.0948 for |m|≤24; ≤1.02 for |m|≤12.**
(m=0: C_D=1.00462, C_A=0; m=1: 1.00643/0.00322.)

Proof. (i) Upper, all j≥1, s≥1 (p_j>0): |1+U/2sζ| ≤ 1+U/(2sX) ⇒ |F_j(sζ)| ≤ E e^{p_j x U} = (1−p_jx)^{−n_j} ≤ (1−p_jx0)^{−n_j} =: U_j (increasing in x; p_jx0 ≤ 25.5/625<1). j=0: |F_0(sζ)| ≤ E|w|^{−1/2} ≤ 1 =: U_0, since |w|≥1+t cosφ≥1.
(ii) Lower, m≥1 (step (3') of mid_cylcorrk2, verbatim, valid for any p≥½): Re F_m(ζ) ≥ L−S, L=(1+n c x)^p (L=1 for m=1), S=(pφx)²/2·n(n+1)(1−px)^{−(n+2)}. L is increasing in x and decreasing in |φ|; S is increasing in x and |φ|. So, WITHOUT any ratio monotonicity (which fails for U_{m−1}/L_m, whose log-derivative can be as low as −2p):
  |F_m(ζ)| ≥ Re F_m(ζ) ≥ Λ_m := L(x1,cosφ0) − S(x0,φ0).  (Λ_m ≥ 0.99999997 all m; Λ_25=2.536.)
(iii) K_0 envelope (step (4), referee-verified): |F_0(sζ)| ≥ c_0 := cos(φ0/2)(1+x0/2)^{−1/2} = 0.996606, |F_0(ζ)| ≤ 1, so E(r) ≥ c_0 s^{−1/2}e^{−(s−1)Reζ}.
(iv) Radial row: K_m' = −(K_{|m−1|}+K_{m+1})/2 (DLMF 10.29.1, K_{−j}=K_j), and the common prefactor √(π/2sζ)e^{−sζ}:
  |K_m'(sζ)|/|K_m(ζ)| ≤ s^{−1/2}e^{−(s−1)Reζ}(U_{|m−1|}+U_{m+1})/(2Λ_m) ≤ C_D E,  C_D:=(U_{|m−1|}+U_{m+1})/(2Λ_mc_0).
  m=0: K_0'=−K_1 and denominator is K_0(ζ) itself: C_D(0)=U_1/c_0.
(v) Angular row: |m K_m(sζ)|/(r) = |β_k||m||K_m(sζ)|/(sX) ≤ |β_k|·2|m|x0·|K_m(sζ)| (s≥1), so C_A:=2|m|x0U_m/(Λ_mc_0).
(vi) m<0: K_{−m}=K_m, |m| enters only; k<0: β_{−k}=conj β_k, only |φ| used. ∎

## Numbers (mid_cylcorrkg_const.py, mpmath 30 digits, closed forms, <1 s — executed; formula evaluation, not Arb; margins ≫ rounding)
 m: Λ_m, C_D, C_A, G — 0: 1,1.00461,0,1.00461 | 1: 1.0000,1.00643,0.00321,1.00643 | 2: 1.00579,1.00528,0.00642,1.00530
 12: 1.24476,1.01918,0.03904,1.01993 | 24: 2.36218,1.09155,0.08343,1.09473 | 25: 2.53641,1.10238,0.08774,1.10586.
 Quote: C_D ≤ 1.103, C_A ≤ 0.088, G ≤ 1.106 (|m|≤25).
Sanity (NOT proof, true Bessel values, k=1,5, Ω=0.40): radial ratio/E = 1.0048 (m=25,s=1), 0.80 (s=1.3), 0.52 (s=3); angular 0.080→0.014. Bounds hold with the expected slack (loss ≈ U_{m+1}/L_m at s=1 small for small m, ~10% at m=25).

## Consequence
In α coordinates (mid_cylcorrk §Consequence), |∇ω_k| ≤ 1.106·|β_k|·e^{x₁/2ν−z}-weighted K_0 envelope ·Σ|α_{k,m}| + (the ∇ of the e^{x₁/2ν} factor, = (1/2ν)|ω_k| bounded by Lemma HK' with 1.064). |β_k| ≤ X1/R = 12.808.
Verified: analytic proof (i)-(vi); constants by explicit formula evaluation. Estimated/not done: Arb enclosure (not needed given margins, referee's call); sup-W of the K_0 envelope at k≠0 (still OPEN, shared with HK'); |m|>25, |k|>5, Ω>0.40 not covered. No MORNING_RUNS entry.

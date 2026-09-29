# mid-cylcorr-kne0: k≠0 analogue of Lemma H (complex-argument K_m ratio bound)
Setting (MID_EXTERIOR §3): ν=0.04, R=25, β_k=√(1+4iνkΩ)/(2ν), ζ_k=β_kR, |k|≤5, |m|≤24, s=r/R≥1. Hypothesis: 0≤Ω≤0.40 (FD value 0.3825 is inside).
φ_k:=arg β_k=½atan(4νkΩ) ≤ 0.1549; X_k:=|ζ_k| ≥ R/(2ν)=312.5.

## Lemma HK (PROVED). For s≥1, 1≤|m|≤24, |k|≤5:
  |K_m(sζ_k)|/|K_m(ζ_k)| ≤ C_S(k,m) s^{-1/2} e^{-(s-1)Re ζ_k},
  |K_0(sζ_k)|/|K_0(ζ_k)| ≥ c_0(k) s^{-1/2} e^{-(s-1)Re ζ_k},
hence |K_m(β_k r)|/|K_m(β_k R)| ≤ C_HK |K_0(β_k r)|/|K_0(β_k R)| with **C_HK = max C_S/c_0 = 1.0607** (worst k=5, m=24; k=0 gives 1.0365, consistent with the classical ratio ≤1 of Lemma H up to the proof's slack).

Proof. (1) Representation (DLMF 10.32.8 type, Re ζ>0, n:=|m|+½, p:=|m|−½, U~Gamma(n,1)):
  K_m(ζ)=√(π/2ζ) e^{-ζ} F_m(ζ),  F_m(ζ)=E[(1+U/(2ζ))^p].
So the ratio equals s^{-1/2} e^{-(s-1)ζ} F_m(sζ)/F_m(ζ); modulus gives the stated exponential factor.
(2) Upper: |1+U/(2sζ)| ≤ 1+U/(2sX), p≥½ ⇒ |F_m(sζ)| ≤ F_m(sX) ≤ F_m(X) ≤ E e^{qU} = (1−q)^{-n}, q=p/(2X).
(3) Lower: w=1+t e^{-iφ}, t=U/(2X). |arg w| ≤ t sinφ ≤ tφ, |w| ≥ 1+t cosφ. For U≤u*:=πX/(pφ), Re w^p=|w|^p cos(p arg w) ≥ (1+t cosφ)^p − (1+t)^p(ptφ)²/2; for U>u*, Re w^p ≥ −(1+t)^p. Hence
  Re F_m(ζ) ≥ F_m(X/cosφ) − (pφ/2X)²/2·n(n+1)(1−q)^{-(n+2)} − 2·2^n e^{-(½−q)u*},
using E[U²e^{qU}]=n(n+1)(1−q)^{-(n+2)} and Chernoff with E e^{U/2}=2^n. F_m(X/cosφ) ≥ (1+n cosφ/(2X))^p by Jensen (p≥1; for m=1 use ≥1).
(4) K_0 (p=−½): |F_0(sζ)| ≥ Re F_0(sζ) ≥ cos(φ/2)E[(1+U/(2sX))^{-1/2}] ≥ cos(φ/2)(1+1/(4X))^{-1/2} =: c_0 (Jensen, convexity; s≥1), and |F_0(ζ)| ≤ E|w|^{-1/2} ≤ 1.
(5) C_S:=(1−q)^{-n}/[lower bound (3)]. Monotone in X↓ and φ↑, so the worst case is X=312.5... (evaluated per k at Ω=0.40 with actual |ζ_k|). K_{-m}=K_m covers m<0. ∎

## Numbers (mid_cylcorrk_const.py, closed-form evaluation, mpmath 30 digits, <1 s)
C_S(5,24)=1.0570, c_0(5)=0.99662, C_HK=1.0607. Tail term ≤1e-50; second-order term ≤2.5e-2 (k=5,m=24).
Sanity (not part of proof): true |K_24 ratio|/|K_0 ratio| at k=1,5, s∈{1.01,1.5,4} = 0.99, 0.74, 0.50 (<1).

## Consequence for mid_extdebyenorm I4 / Lemma H at k≠0
In α coordinates, ω_k(r,θ)=e^{x₁/2ν}Σ_m α_{k,m} e^{-z} K_m(β_kr)/K_m(ζ_k) e^{imθ}, so
  |ω_k(r,θ)| ≤ C_HK·e^{x₁/2ν−z}|K_0(β_kr)|/|K_0(ζ_k)|·Σ_m|α_{k,m}|,
i.e. the k≠0 pointwise bound = C_HK × (the single-mode K_0 envelope), exactly the structure of Lemma H with an extra factor 1.0607. Also gives the needed LOWER bound for the α→S_j conversion: |K_m(ζ_k)| ≥ √(π/2X) e^{-Re ζ}·Re F_m(ζ) ≥ √(π/2X)e^{-Re ζ}·(1−0.025) (no Λ_m blow-up for |m|≤24).
Status: VERIFIED analytically; constants are float/mpmath evaluations of explicit closed forms (not Arb-enclosed; margins ≥1e-3 relative, so rounding is irrelevant). OPEN: W·sup of the K_0 envelope at k≠0 (the analogue of √(1+R)/(1−1/8aR)) not recomputed; gradient rows; |k|>5; Ω>0.40.

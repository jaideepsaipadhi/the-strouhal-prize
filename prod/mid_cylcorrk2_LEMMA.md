# mid-cylcorrk-fix: amended Lemma HK (supersedes constants of mid_cylcorrk_LEMMA.md)
Setting unchanged: ν=0.04, R=25, β_k=√(1+4iνkΩ)/(2ν), ζ_k=β_kR, 1≤|m|≤24, |k|≤5, s≥1, hypothesis 0≤Ω≤0.40.
Uniform facts: X_k=|ζ_k|=R|1+4iνkΩ|^{1/2}/(2ν) ≥ R/(2ν)=312.5 =: X0; |φ_k|=½atan(4ν|k|Ω) ≤ ½atan(0.8)=0.154851 =: φ0.
Negative k: β_{-k}=conj β_k, all bounds use |φ|. K_{-m}=K_m.

## Lemma HK' (PROVED, uniform in Ω∈[0,0.40]):
  |K_m(β_k r)|/|K_m(β_k R)| ≤ C_HK |K_0(β_k r)|/|K_0(β_k R)|,  r≥R,  **C_HK = 1.064**,
  and |K_m(ζ_k)| ≥ 0.97·√(π/2X_k)·e^{-Re ζ_k}  (|m|≤24).

Proof. Steps (1),(2),(4) of mid_cylcorrk_LEMMA.md unchanged (referee-verified). Notation x:=1/(2X), c:=cosφ, p=|m|−½, n=|m|+½, q=px.
(3') Lower bound, NO split / Chernoff: w=1+te^{-iφ}, t=Ux. cos y ≥ 1−y²/2 for all real y, so
  Re w^p = |w|^p cos(p arg w) ≥ |w|^p − |w|^p (p arg w)²/2 ≥ (1+tc)^p − (1+t)^p (ptφ)²/2,
using 1+tc ≤ |w| ≤ 1+t, |arg w| ≤ t sinφ ≤ tφ. With (1+t)^p ≤ e^{qU}, E[U²e^{qU}]=n(n+1)(1−q)^{-(n+2)} and Jensen (p≥1; ≥1 for m=1):
  Re F_m(ζ) ≥ L − S,  L:=(1+ncx)^p (L:=1 if p<1),  S:=(pφx)²/2·n(n+1)(1−q)^{-(n+2)}.
Upper: |F_m(sζ)| ≤ U_m:=(1−q)^{-n}. So C_S ≤ (U_m/L)/(1−S/L).
(5') Monotonicity (replaces the false "worst at Ω=0.40" claim; no curve (X(Ω),φ(Ω)) needed — we bound on the rectangle X≥X0, |φ|≤φ0):
  (a) g(x)=ln(U_m/L)=−n ln(1−px)−p ln(1+ncx): g'(x)=np/(1−px)−npc/(1+ncx) ≥ 0 (c≤1), and g decreases in c. So U_m/L is increasing in x (decreasing in X) and increasing in |φ|.
  (b) ln(S/L)=const+2lnφ+2ln x−(n+2)ln(1−px)−p ln(1+ncx); d/dx = 2/x+(n+2)p/(1−px)−npc/(1+ncx) > 2/x−np ≥ 0 since x ≤ 1/625 and np ≤ 24.5·23.5=575.75<1250. Increasing in |φ| (φ² and c↓). (For m=1, L=1 and S is trivially monotone.)
  (c) c_0=cos(φ/2)(1+x/2)^{-1/2} is decreasing in x and in |φ|.
Hence C_S/c_0 is maximised at the corner (X0,φ0), for every k, Ω∈[0,0.40]. ∎

## Numbers at corner X0=312.5, φ0=0.1548515 (mpmath 30 digits, closed forms, <1 s, inline check)
 m=1: 1.00461; m=12: 1.01129; m=24: C_S=1.05973, c_0=0.996606, C_S/c_0=1.063340 (max over m, attained m=24).
 => C_HK := 1.064 (margin 6.6e-4). Agrees with referee's 1.06334.
 Lower bound: S ≤ S(m=24, corner)=0.029239, L≥1 ⇒ Re F_m(ζ_k) ≥ 0.97076 ≥ **0.97** (replaces 0.975).
 (S monotone increasing in x, |φ| by (b) with L-factor dropped; also increasing in m.)

## Consequence: the I4 / Lemma H k≠0 statement holds with factor 1.064 for all Ω∈[0,0.40], |k|≤5, |m|≤24.
Status: analytic proof VERIFIED by me; constants are mpmath evaluations of explicit closed forms (not Arb; margins ≥6e-4 relative ≫ rounding).
OPEN (unchanged): certified Ω∈[0,0.40]; sup-W of K_0 envelope at k≠0; gradient rows; |k|>5; |m|>24. No MORNING_RUNS entry.

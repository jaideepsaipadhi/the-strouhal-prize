# mid-cylcorrk-tailm: Lemma HK for all m, uniform (supersedes the need for Debye in HK)
Setting: β_k=√(1+4iνkΩ)/(2ν), ζ=β_kR=Xe^{iφ}, |φ|=½atan(4ν|k|Ω)<π/4 for EVERY k, Ω≥0. s=r/R≥1.

## Lemma HK∞ (PROVED). For all real ν≥μ≥0 (in particular all integers |m|, with K_{-m}=K_m), all s≥1, all |arg ζ|<π/4:
  |K_ν(sζ)|/|K_ν(ζ)| ≤ |K_μ(sζ)|/|K_μ(ζ)|;   with μ=0:  **C_HK = 1** for all m, all k, all Ω≥0.
  Also  K_ν(|ζ|) ≤ |K_ν(ζ)| ≤ K_ν(Re ζ)  (all ν≥0).
No m-range restriction; the q=p/(2X)<1 constraint of HK/HK' disappears.

Proof.
(1) Macdonald's product formula (DLMF 10.32.18): K_ν(x)K_ν(y)=½∫_0^∞ exp(−t/2−(x²+y²)/(2t)) K_ν(xy/t) dt/t, valid for |ph x|,|ph y|<π, |ph(x+y)|<π/4.
 Take x=sζ, y=sζ̄: x+y=2sXcosφ>0 (ph 0), xy=s²X², x²+y²=2s²X²cos2φ. Since ν is real, K_ν(ζ̄)=conj K_ν(ζ), so
  |K_ν(sζ)|² = ½∫_0^∞ exp(−t/2 − s²X²cos2φ/t) K_ν(s²X²/t) dt/t.
 Substitute t=s²τ:  |K_ν(sζ)|² = ½∫_0^∞ e^{−s²τ/2} g_ν(τ) dτ,  g_ν(τ):=exp(−X²cos2φ/τ) K_ν(X²/τ)/τ > 0.
 Hence  |K_ν(sζ)|²/|K_ν(ζ)|² = E_{π_ν}[exp(−(s²−1)τ/2)],  π_ν(dτ) ∝ e^{−τ/2}g_ν(τ)dτ (a probability measure).
(2) Order in ν: dπ_ν/dπ_μ ∝ K_ν(X²/τ)/K_μ(X²/τ). Claim: y↦K_ν(y)/K_μ(y) is decreasing on y>0 for ν>μ≥0.
 Proof: K_ν(y)=∫_0^∞e^{−y cosh u}cosh(νu)du, so K_ν/K_μ = E_{ρ_y}[h(u)], h=cosh νu/cosh μu, ρ_y ∝ e^{−y cosh u}cosh(μu)du.
 h'(u)/h = ν tanh νu − μ tanh μu ≥ 0 (u≥0), so h increasing; dρ_{y2}/dρ_{y1} ∝ e^{−(y2−y1)cosh u} decreasing in u for y2>y1,
 so ρ_{y2} ≤_st ρ_{y1} and E_{ρ_{y2}}h ≤ E_{ρ_{y1}}h. ∎(claim)
 Since y=X²/τ is decreasing in τ, dπ_ν/dπ_μ is increasing in τ: π_ν ≥_lr π_μ ⇒ π_ν ≥_st π_μ.
(3) τ↦exp(−(s²−1)τ/2) is nonincreasing (s≥1), so E_{π_ν}[·] ≤ E_{π_μ}[·]. Take square roots. ∎
(4) Two-sided bracket: in (1) with s=1, cos2φ≤1 gives g_ν ≥ exp(−X²/τ)K_ν(X²/τ)/τ, i.e. |K_ν(ζ)|² ≥ K_ν(X)² (same formula at φ=0).
 Upper: |K_ν(ζ)| ≤ ∫_0^∞|e^{−ζcosh u}|cosh νu du = K_ν(Re ζ) (DLMF 10.32.9, Re ζ>0).

## What the NK truncation needs, and coverage
- Finite block |m|≤24 (mid_extdebyenorm I1), tail |m|>24 = "exact tail block" (α-tail in ℓ¹_w, MIDDLE_LOG L-αw). The tail needs a bound for ALL |m|>24, so a finite m-range cannot suffice. HK∞ covers every m (and every k, every Ω≥0), with C_HK=1, improving 1.064 of HK' also on |m|≤24.
- Consequence (α coordinates, as in mid_cylcorrk §Consequence): |ω_k(r,θ)| ≤ e^{x₁/2ν−z}|K_0(β_kr)|/|K_0(ζ_k)|·Σ_{all m}|α_{k,m}| — pointwise, no Λ_m blow-up, no Debye remainder.
- Lower bound for α→S_j: |K_m(ζ_k)| ≥ K_m(X_k) for all m. This is LOOSE by up to e^{X(1−cosφ)} (≈46 at k=5, Ω=0.4; checked) versus the √(π/2X)e^{−Reζ}·0.97 of HK' for |m|≤24. For |m|>24 it is the only proved bound; whether the factor matters depends on how S_j is used (it only affects the α↔physical conversion, not the ratio lemma).

## Sanity (NOT proof; mpmath besselk, seconds): k=1,5,20, Ω=0.4, m∈{0,24,25,100,400,1000}, s∈{1.01,1.5,3}:
 ratio/K_0-ratio ≤ 1 in all cases (0.99→1e-280), bracket K_m(X)≤|K_m(ζ)|≤K_m(Reζ) holds in all cases.

## Status
VERIFIED (analytic, relies only on DLMF 10.32.18, 10.32.9 and elementary stochastic ordering): HK∞, bracket.
OPEN: gradient rows for |m|>25 (HKG). Route: K_m'=−(K_{m−1}+K_{m+1})/2 and |K_{m±1}(sζ)|/|K_m(ζ)| = [HK∞ ratio ≤ E(r)]·|K_{m±1}(ζ)/K_m(ζ)|;
 needs an upper bound on |K_{m+1}(ζ)/K_m(ζ)| (via (1): ratio of π-expectations of K_{m+1}/K_m(X²/τ) ≤ 1+(2m+1)τ/X² (Segura-type), then E_{π_m}τ). Not done. Angular row: m|K_m|/r grows like m/R — the tail norm must carry the weight |m| (consistent with L-αw).
No computation needed; no MORNING_RUNS entry.

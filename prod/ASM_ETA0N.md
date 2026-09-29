# ASM_ETA0N — can η₀ₙ < 1? Moving the exterior 0↔±1 background coupling into A (asm_eta0n_, round 1, awaiting referee)
Pure math. The only computation was a <1 s evaluation of closed forms, inline and not saved. No MORNING_RUNS entry.
Inputs reused: ASM_K0PM1 §3 (η₀ₙ ≤ ‖A‖(2a₁/(1+R)+max(a₁,b̄₁))), ASSEMBLY_LOG l.349 (‖A‖ ≥ (1−Z₀)/|λ_amp|),
l.180 (A₁(200)=0.0664, c₁=5.852e-3, b_in=29.3 and tail products 41–56), and the NK cap λ_amp²/4 ≈ 1e-4–4e-4.

## 1. Verdict: η₀ₙ < 1 is NOT achievable as designed [PROVED structure; the numbers are ESTIMATED]
Lemma 1. The E_n0 bound contains the monomial v̄₁ω₀. For this the bound sup_{r>R}|v̄₁|·‖ω₀‖ is attained up to
a constant: take ω₀ as a bump localized where |v̄₁| is near its sup. So any Y-bound of E_n0 is ≥ c·a₁. Hence
  η₀ₙ ≥ c·‖A‖·a₁ ≥ c(1−Z₀)·a₁/|λ_amp|.
Numbers [ESTIMATED]: a₁(200) ≈ 0.066. The Floquet cap gives |λ_amp| ≈ 0.02–0.04, so ‖A‖ ≳ 25–50, which is consistent
with b_in = 29.3 and ‖A‖ ≈ 41–75 from the tail products. So η₀ₙ ≈ ‖A‖·1.01·a₁ ≈ 2.0 (‖A‖=29.3) to 5.0 (‖A‖=75).
This is > 1 in every scenario, and b̄₁ can only make it larger. Enlarging R does not help (Fact B of K0PM1 plus
C_D ~ √R). Diagonal reweighting does not help either (Fact A: invariance). CONCLUSION: the background coupling must be
moved into A.

## 2. Design: background coupling inside the certified inverse
Write the exterior k∈{0,±1} linearization at x̄ as DF = D + B. Here D is block-diagonal in k (Oseen/DtN parts) and
B is the background multiplication v̄₁ω₀ + v₀ω̄₁ (0→±1) plus ω̄₁-, v̄₁-terms (±1→0). Choose R₂ > R and split B = B_N + B_rem:
- B_N = the coupling on the annulus R < r < R₂, with v̄₁ and ω̄₁ replaced by their finite spectral representations
  (Chebyshev in ln r × Fourier, the same basis as x̄: these coefficients ARE x̄ data, so the replacement is exact on x̄'s
  own exterior representation, and only its truncation beyond the x̄ grid counts);
- B_rem = the coupling restricted to r > R₂, plus (if x̄'s exterior is itself truncated) the projection error on the annulus.
The certified part A is built as an approximate inverse of D + B_N. The annulus R..R₂ therefore becomes part of the numerical block,
with 3 time modes k=0,±1 only. The DtN boundary moves from R to R₂.

Theorem 2 (additivity) [PROVED, elementary]. Let A: Y→X be bounded. Then
  ‖I − A·DF‖ ≤ ‖I − A(D+B_N)‖ + ‖A‖·‖B_rem‖.
Proof. I − A·DF = (I − A(D+B_N)) − A·B_rem, then the triangle inequality. ∎
So the leftover enters Z₁ additively as η_rem := ‖A‖·‖B_rem‖, with no product against e₀·C_D, and with no Neumann series
in the 0↔±1 coupling. (The K0PM1 "additive" design argument is now a theorem, provided the left term is certified
numerically, i.e. A includes B_N.) Also ‖B_rem‖ ≤ 2a₁(R₂)/(1+R₂) + max(a₁(R₂), b̄₁(R₂)) + ε_proj by the K0PM1 §2 and
K0N §5 bounds applied with R → R₂. This inherits their caveats: h-velocity, the C^α part, and the Y₁-weight mismatch.

## 3. Required R₂ [ESTIMATED]
Model: a₁(r) ≈ 0.0664·e^{−c₁(r−200)}, with c₁ = 5.852e-3 (the Oseen k=1 wake decay β₁ ≈ νΩ²). Requiring η_rem ≤ 1/2 with the
a₁ term alone gives R₂ ≈ 432 (‖A‖=29.3), 490 (41.1) and 541 (55.6). b̄₁ carries the polynomial weight (x^{3/2}, whose max is at
x = 3/(2c₁) ≈ 256). Past that point the weight only slows the decay, so R₂ ≈ 600–800 is needed. That is ESTIMATED: it needs x̄'s real ω̄₁.
Cost risk: ‖A‖ may itself grow with R₂ (C_D ~ √R₂ in K0CYL). The balance ‖A(R₂)‖·a₁(R₂) < 1/2 still closes because the
decay is exponential and the growth polynomial. But the numerical annulus [R, R₂] with Chebyshev in ln r is only
ln(R₂/R) ≈ 1.4 decades longer. This is cheap in r. In θ, the wake width ~ √(νr) sets the Fourier count.

## Status
| piece | status |
|---|---|
| η₀ₙ ≥ c‖A‖a₁ (attained monomial) ⇒ η₀ₙ ≈ 2–5 > 1 | structure PROVED, numbers ESTIMATED (a₁, ‖A‖ indicative) |
| Theorem 2: leftover enters Z₁ additively | PROVED |
| ‖B_rem‖ bound at R₂ | PROVED modulo K0PM1 caveats (h-velocity, C^α, Y₁ weight) |
| R₂ ≈ 430–800 | ESTIMATED (needs x̄ exterior a₁, b̄₁) |
| forward team: include k=0,±1 background on annulus [R,R₂] in the certified inverse | DESIGN, not built |

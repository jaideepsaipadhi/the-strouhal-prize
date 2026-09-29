# ndtn_BOUNDS — ℓ₁, ℓ₂, m₁, m₂ for the Oseen DtN rows as omann.py implements them

Item: dtn-lm-bounds. Definitions: nspec_ROUTEB §3 / ASM_YNORM §3. Pure mathematics, plus two checks that each took under a second: (i) ‖Dth‖∞ and ‖D2th‖∞ read off an omann object; (ii) a finite-difference sanity check of the q2′ and q2″ formulas. No .py file was edited. Nothing goes into MORNING_RUNS.

Labels: [P] proved, given the stated inputs. [E] estimated or indicative. [F] a finding that changes the plan.

## 0. The object being bounded (read from omann.py, fix=True branch)
The code uses ν = 1/Re = 0.02, λ = 1/(2ν) = 25, ξ = log r (so D_ξ = r∂_r) and λ_e = ±ikΩ (the sign does not affect any bound). It sets
  z = R·μ with μ = λ(1+iε)^{1/2}, where ε = 4νkΩ = 0.08kΩ; t = λ/μ = (1+iε)^{-1/2}; j2 = 1 − 1/z; c = cosθ, s = sinθ.
  q2 = z(tc−1) − ½ + j2/(8z) + j2(z t² s²/2 + t c/2),  tsin = j2 t s,  c2 = j2/(2z),  rs = 1/(1−q2).
For k ≠ 0 the ω-DtN row at r = R is
  **Row_k(Ω)h = rs·L_Ω h, where L_Ω = D_ξ − q2 − tsin·D_θ − c2·D²_θ**
with one-sided FD for D_ξ (3,−4,1)/(2Δξ) and the spectral matrices Dth, D2th.
**ψ-DtN rows:** D_ξψ + Lam·ψ − R·s_src·D. Lam is the Laplace |m|, and s_src uses z0 = λR, so the row does not depend on Ω. The row also has no ω term. So the M_k of the ASM docs is **absent** from the implemented F.

## 1. Exact Ω-derivatives [P, algebra; FD-checked to 4 digits]
The algebra uses 2νλ = 1, zt = λR, z′ = ikRt and t′ = −2iνk t³, where ′ = ∂_Ω. From these:
- **q2′ = −ikR t(1 + t²s²/2) + O(k)**, with |O(k)| ≤ 0.2k. The O(k) collects the t′c/2, t²s²/2 and j2′ pieces.
- **q2″ = −2νk²R t³(1 + 3t²s²/2) + O(k²)**, with |O(k²)| ≤ 0.02k². The FD check gives max|q2″|/k² = 9.99 against the bound 5νR·… = 10.
- |tsin′| ≤ 0.0401k|s| and |tsin″| ≤ 4.8e-3·k²|s|.
- |c2′| ≤ 8.006e-6·k and |c2″| ≤ 9.6e-7·k².
- For real Ω, |t| ≤ 1, so every bound above holds uniformly in Ω. **They do not depend on r.**

## 2. Lower bound for |1 − q2| [P]
Write 1/t = a + ib, with a = √((√(1+ε²)+1)/2) ≥ 1 and b = ε/(2a). The leading term is z(tc−1) + z t²s²/2 = λR[c − 1/t + t s²/2]. From this:
- Re: Re q2 ≤ −λR(1−c)²/2 + 3e-4. So |1−q2| ≥ 0.9997.
- Im: |Im q2| ≥ λR·b·(1 + s²/(2√(1+ε²))) − 1.001, and λR·b ≥ RkΩ(1+ε²)^{-1/4}.
- Hence **|1−q2| ≥ Λ_k(Ω)(1 + s²/(2√(1+ε²))), where Λ_k(Ω) := RkΩ(1+ε²)^{-1/4} − 1.001.** At Ω̄ = 0.38249: Λ₁ = 37.24, Λ₂ = 75.43 and Λ₃ = 113.5.

The row scaling therefore divides by about RkΩ. At θ = 0 this is the Im part (Ω-transport), not the O(1) Re part.

## 3. Weights and discrete facts used
- The output row weight is Ŵ(R,θ_j)³. The trace input is h_k(R,θ_l), with Ŵ³|h_k| ≤ n_k (a_k = 3 for k ≠ 0).
- Dth and D2th are nonlocal in θ. Moving the weight across them costs the circle ratio (Ŵmax/Ŵmin)³ = 2^{3/2} = 2.83 [P, ASM_YNORM §1].
- ‖Dth‖∞ = 295.16 and ‖D2th‖∞ = 2.101e4. These are the Nt = 32, a = 0.9 wake-map matrices [P up to fp rounding; a row-sum of a 32×32 matrix]. Both scale with the grid: roughly Nt/min Δθ and its square.
- One-sided D_ξ reaches the points r_{i−1} and r_{i−2}. The Ŵ³ weight ratio across them is ≤ e^{3Δξ} = 1.245, and the row sum is 4/Δξ. That gives |Ŵ³D_ξh| ≤ 68.1·n [P].
- sup_s |s|/(1+s²/2) = 1/√2.

## 4. ℓ₁ = sup_{k≠0} Λ′*_k/|k|

### 4a. As coded (rs depends on Ω) [P, and bad]
∂_Ω Row = q2′rs²·(D_ξ − 1 − tsin D_θ − c2 D²_θ) + rs·(−q2′ − tsin′D_θ − c2′D²_θ).
The first bracket comes from rs′ = q2′rs², and it contains D_ξ and D_θ at full strength. Its coefficient obeys
  |q2′|·|rs|² ≤ (1+ε²)^{1/2}(R+0.2)k / Λ_k(Ω̄−r)² = 0.0763 at k = 1 (FD value 0.068).
The first bracket alone contributes
  0.0763·(68.1 + 1 + 2.83·1.001·‖Dth‖ + 2.83·2e-4·‖D2th‖).
So **ℓ₁(as coded) ≈ 66 + 3.3 ≈ 70** at k = 1, and that is the sup over k. The per-k values are 66.3/|k| + …
[F] Most of this comes from D_θ through tsin: 0.0763·836 ≈ 64. With ‖A‖ ≈ 150 this would make Z₂ ≈ 1e4.

### 4b. Recommended: freeze the row scaling, rs̄ := rs(Ω̄) [P]
Scaling a row by a nonzero factor that does not depend on Ω leaves the zero set unchanged. It changes Y0, Z0 and A consistently, and A is recomputed anyway. With rs̄:
  ∂_Ω Row = rs̄·(−q2′ − tsin′D_θ − c2′D²_θ).
For every real Ω the three parts obey:
- **C⁽⁰⁾_k** = sup|rs̄ q2′| ≤ (1+ε̄²)^{1/2}(R+0.2)k / Λ_k(Ω̄). Here ε̄ = 0.08kΩ̄, and the s-dependence is removed by the ratio bound of §2. Values: **2.692** (k=1), 2.662 (k=2), 2.660 (k=3). This is a multiplication operator, so the weight commutes with it exactly.
- **C⁽¹⁾_k** ≤ 0.0401k·(1/√2)/Λ_k·‖Dth‖·2.83 = **0.636** (k=1).
- **C⁽²⁾_k** ≤ 8.006e-6·k/Λ_k·‖D2th‖·2.83 = **0.0128** (k=1).

Each C_k is bounded uniformly in k, and ℓ₁ divides by |k|, so k = 1 attains the sup:
  **ℓ₁ ≤ 3.34** [P for the implemented discrete rows with frozen rs̄, R = 100, Re = 50, Ω̄ = 0.38249; independent of r and ρ].

The general formula is
  ℓ₁ ≤ max_k [ (1+ε̄_k²)^{1/2}(R+0.2)k + (2^{3/2}/√2)(0.0401k)‖Dth‖ + 2^{3/2}·8.006e-6·k·‖D2th‖ ] / (|k|·Λ_k(Ω̄)).
The leading term is ≈ 1/Ω̄ = 2.61. It is not "≈ 1" as ASM_YNORM guessed, because the row is normalised by |1−q2| ≈ RkΩ, not by R.

## 5. ℓ₂ = Σ_{k≠0} ρ^{|k|}Λ″*_k t_k(ω̄) [P for Λ″*, E for t_k]
With frozen rs̄: ∂²_Ω Row = rs̄·(−q2″ − tsin″D_θ − c2″D²_θ). The (1+1.5s²)/(1+s²/2.001) ratio is ≤ 1.667, so
  Λ″*_k ≤ [(2νRk²·1.667 + 0.02k²) + 4.8e-3k²·(1/√2)·2.83‖Dth‖ + 9.6e-7k²·2.83‖D2th‖] / Λ_k(Ω̄)
       = **0.257 (k=1), 0.508 (k=2), 0.760 (k=3)**, i.e. about 0.25|k|.
With t₁(ω̄) ≤ 4.6e-3 [E: the ASM_YNORM outer-ring value from the inferred npy layout] and the ±k doubling:
  **ℓ₂ ≈ 2·0.257·4.6e-3·ρ = 2.4e-3·ρ** [E; the formula is P]. The k ≥ 2 terms carry t_k ≲ 1e-8·ρ^k and are negligible.
This is independent of r. As coded (rs varies with Ω), ℓ₂ picks up the terms 2q2′²rs³ + q2″rs² times the full L. That gives ≈ 2·0.0763·(1.5R/Λ₁)·905 ≈ 0.6 per unit t₁, so ≈ 6e-3ρ [E]. It stays small.

## 6. m₁, m₂ [P for the implemented F]
The ψ-DtN rows in omann (Laplace Lam, and s_src at z0 = λR, Ω-free) contain no ω and no Ω. So **m₁ = m₂ = 0** for F as coded.
Caveat [F]: this bounds the implemented model DtN, not the exact Oseen DtN. The differences are (a) the exact M_k coupling (ω → ψ-flux), whose Ω-dependence carries the ~171-long downstream layer, and (b) the asymptotic truncation of q2 (its O(m⁴/z³) remainder). Both are part of the truncation/exterior-model error, and they must be charged to L_ext/D3_EXTERIOR or to a residual term, not to Lip. The same applies to the ψ-row, which uses Laplace |m| instead of the Oseen DtN.

## 7. Consequence for Lip (nspec §3)
With frozen rs̄: Lip = max(2, 1 + ℓ₁ + m₁, ℓ₂ + m₂) + L_ext + L_mix ≤ max(2, 4.34, 0.003ρ) = **4.34** + L_ext + L_mix [P given ‖Dth‖ and ‖D2th‖, with ℓ₂ E].
As coded: Lip ≈ 71 [P as an upper bound; the true value is likely ≈ 60–70].
Option (ASM_YNORM §5): set w_Ω = 1 + ℓ₁ = 4.34, which gives Lip = 2 at the price of the Ω row of A.

## 8. Verified vs estimated, and open items
Verified [P]:
- the derivative formulas;
- the |1−q2| lower bound;
- C⁽⁰⁾, C⁽¹⁾, C⁽²⁾, Λ″*_k;
- ℓ₁ ≤ 3.34 (frozen) and ≤ ~70 (as coded, k = 1);
- m₁ = m₂ = 0 for the coded ψ rows;
- r-independence for real Ω.

Estimated [E]:
- t₁(ω̄) = 4.6e-3, and therefore the value ℓ₂ ≈ 2.4e-3ρ.

Scope limits:
- The bounds are for the discrete operator. They scale with ‖Dth‖ and ‖D2th‖, so refining Nt changes C⁽¹⁾ and C⁽²⁾. In the continuum, D²_θ is not controlled by X, and ℓ₁ = ∞ unless X is enlarged. The D_θ term could instead be bounded through the gradient slot, with coefficient 1.08 on Ŵ²|∇ω|.
- The ‖·‖∞ values are floating-point. Interval-summing them with d5fast is trivial when the certificate is assembled.

Open:
1. Code change (not mine to make): freeze rs at Ω̄ in the NK operator. A new file should do this; omann/corb should not be edited.
2. t_k(ω̄) from the new orbit x̄.
3. The model-vs-exact DtN error (§6 caveat), which goes into D3/L_ext.
4. With ρ < 1 or any ρ: nothing here depends on ρ except ℓ₂ ∝ ρ^{|k|}.

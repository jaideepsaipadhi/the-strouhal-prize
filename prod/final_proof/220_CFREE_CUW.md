# 220 — C_free proved (arb, closed-form b_n, sup at contact proved); C_u^W with the cylinder correction
Parameters: ν = 2/65, R₀ = 200, a = 1/(2ν) = 16.25. Inputs: 207 §1 + Ref., 213 §2–3 + Ref., ASM_N57 §1, ASM_N57V §1/§4′.
Scripts (scratchpad `a220/`): `bnf.py` (float closed form), `un.py` (tail bound U_n, float), **`cfree_cert.py N NP` (arb, the certificate)**,
`bn_arb.py` (per-mode acb.integral cross-check, n ≤ 7), `cyl.py NT r0 NA` (wall correction), `cuw_exact.py` (exact-kernel C_u^W at the axis).
Run: `OMP_NUM_THREADS=1 python3 cfree_cert.py 481 4500` (168 s, python-flint 0.9, prec 3913 bits); `python3 cyl.py 1024 3e-3 720` (~4 min).

## 1. C_free. Status: **CLOSED (arb)**: C_free ∈ [0.032336, 0.032565]; sup at the contact point **PROVED**
Notation of 207 §1: b_n(z) = (2π)⁻¹∫_{R₀}^∞dx x^{-½}(x/R₀)^{(1−n)/2}∫K(z − (x, √(νx)η))e_n(η)dη, n odd, e_n orthonormal in H; C_free = sup_z σ_max[b_n(z)].
Write b := b₁ + i b₂, s = x − R₀, c(x) = √(νx), m = (n−1)/2.

**Step 1 (Cauchy kernel, Fourier).** Let s̃ := R₀ − z₁ + s ≥ s for every z with z₁ ≤ R₀. Then K₁ + iK₂ = 1/((y′ − z₂) + i s̃) = −i∫₀^∞dt e^{−ts̃}e^{it(y′−z₂)}.
**Step 2 (Hermite functions, Fourier).** ∫He_n(ξ)e^{−ξ²/2}e^{ikξ}dξ = √(2π)(ik)^n e^{−k²/2}. So F_n(κ) := ∫e_n(η)e^{iκη}dη = A_n iⁿ κⁿ e^{−κ²},
with A_n = 2^{¼}(2π)^{¼}2^{n/2}/√(n!). (Hand check at n = 1 done.)
**Step 3 (closed form).** Integrate in η, then in t, with u = t·c(x):
  b_n(z) = −(2π)⁻¹∫₀^∞ds x^{-½}(R₀/x)^m ∫₀^∞dt e^{−ts̃ − itz₂}F_n(t c(x)).
At z = (R₀, 0) the phase is −i·iⁿ = ±1 for every (s, t), so b_n is real and
  |b_n(R₀,0)| = (2π)⁻¹A_n ∫₀^∞ds (√ν x)⁻¹(R₀/x)^m J_n(s/c(x)),  J_n(α) := ∫₀^∞uⁿe^{−αu−u²}du.
The integrals converge absolutely, which justifies the Fubini steps.

**Lemma 1 (sup at contact).** |e^{−ts̃ − itz₂}| = e^{−ts̃} ≤ e^{−ts}. The triangle inequality in (s, t) then gives |b_n(z)| ≤ |b_n(R₀,0)| for every z with z₁ ≤ R₀
(the whole half-plane, not just the disc). σ_max ≤ Frobenius, and at the contact point the 2×n matrix has rank 1 (row b₂ ≡ 0). Hence
  **C_free = sup_{z₁≤R₀} σ_max[b_n(z)] = (Σ_{n odd} b_n(R₀,0)²)^{½}.** This replaces the θ-scans of 207/213 (grid evidence) by a proof. No
subharmonicity is needed.

**Head (arb, `cfree_cert.py`).** Two facts are used: ∫_α^β J_n = J_{n−1}(α) − J_{n−1}(β), and all factors are monotone (J_n decreasing, s/c(x) increasing,
x⁻¹(R₀/x)^m decreasing). On a partition 0 < 10⁻⁴ < … < S = 2000 (NP geometric cells), the upper sum is
  Σ (√ν x_i)⁻¹(R₀/x_i)^m c_{i+1}[J_{n−1}(s_i/c_{i+1}) − J_{n−1}(s_{i+1}/c_{i+1})],
and the lower sum is the same with i ↔ i+1 in the prefactor and c_i. The tail s > S uses J_n(α) ≤ n!/α^{n+1}, which gives ≤ n!ν^{n/2}R₀^m/(nSⁿ).
J_k at point values come from J₀ = (√π/2)e^{α²/4}erfc(α/2), J₁ = ½ − αJ₀/2, J_{k+1} = (kJ_{k−1} − αJ_k)/2. This forward recurrence is unstable,
so the precision is sized to N·log₂(α_max) + 96 bits and arb tracks the loss. Cross-check: acb.integral per mode (`bn_arb.py`) gives b₃ = 0.01069228286,
b₅ = 0.00713976052, b₇ = 0.00548833834, all inside the enclosures below.

**Lemma 2 (tail, analytic, every n ≥ 3 and any S > 0).** Let c* = √(ν(R₀+S)), k = mc*/(R₀+S), ρ = R₀/(R₀+S). Then
  |b_n| ≤ U_n(S) := (A_n/2π)·[ (c*/(√ν R₀))·(Γ(n/2)/2)·√(n/2)/(√(n/2)+k) + (Γ((n+1)/2)/2)·ρ^m/(√ν m) ].
Proof. For s ≤ S: x⁻¹ ≤ R₀⁻¹, (R₀/x)^m ≤ e^{−ms/(R₀+S)} (since ln(1+t) ≥ t/(1+t)), and J_n(s/c) ≤ J_n(s/c*). Then
∫₀^∞e^{−κs}J_n(s/c*)ds = c*∫uⁿe^{−u²}/(u+k)du ≤ c*(Γ(n/2)/2)·ū/(ū+k), by Jensen (u/(u+k) is concave and increasing) with
ū = Γ((n+1)/2)/Γ(n/2) ≤ √(n/2) (Wendel). For s ≥ S: J_n ≤ J_n(0) and ∫_S^∞x⁻¹(R₀/x)^m ds = ρ^m/m. ∎
U_n(S) is decreasing in n for fixed S: each factor is. The tail sum is taken over geometric blocks (ratio 1.02), with S optimised per block and U
evaluated in arb at the block start, up to n = 10⁹. The remainder n > 10⁹ uses S = R₀, √(2ⁿΓ(n/2)²/n!) ≤ π^{¼}2^{¾}(n+1)^{¼}/n (Wendel) and
ratio ≤ √(n/2)/k. That term is ~n^{-5/4} and contributes 3.7e-12; the ρ^m = 2^{−m} part is < 2^{−10⁸}.
Sharpness: U_n/|b_n| = 1.22 (n = 41), 1.08 (121), 1.04 (241); U₉₆₁ = 1.094e-4 vs the float |b₉₆₁| = 1.081e-4 (213). Asymptotically U_n ~ n^{-5/4}
(the q^m factor), so the 213 fits n^{-0.8}…n^{-0.85} were pre-asymptotic.

| N (head) | NP | head upper / lower | Σ_{n>N}U_n² | **C_free enclosure** | time |
|---|---|---|---|---|---|
| 41 | 600 | 0.031608 / 0.031507 | 7.46e-5 | [0.031507, 0.032766] | 2 s |
| 241 | 1500 | 0.032264 / 0.032205 | 2.06e-5 | [0.032205, 0.032582] | 17 s |
| 481 | 2000 | 0.032382 / 0.032330 | 1.22e-5 | [0.032330, 0.032570] | 82 s |
| **481** | **4500** | **0.032376 / 0.032336** | **1.22e-5** | **[0.032336, 0.032565]** | 168 s |

Mode enclosures (N = 481, NP = 4500): b₁ ∈ [0.0263306, 0.0263771] (the upper end includes the s > 2000 tail √ν/2000, which is real mass, not
slack); b₃ ∈ [0.01069149, 0.01069307]; b₄₁ ∈ [1.39076e-3, 1.39106e-3]; b₄₈₁ ∈ [1.93710e-4, 1.93828e-4].
Consistency: the float head(961) = 0.032459 of 213 lies inside the enclosure. The old float b₁ = 0.02638 was 0.02% high.

**Result: C_free ≤ 0.03257 (PROVED, arb).** This replaces 0.0327 / 0.0326 (IND) and closes (T-b) of 207/213 and Referee 207 notes (a) and (b).
Downstream (207 §1): C_tr = 0.03257 + 8.2e-4 (R-b) = **0.0334**, and E_int^BS (Neumann) = (0.03257 + 8.2e-4 + 7.9e-4)·89 = **3.04·Lip_int**.
The verdicts do not change (DtN stands). Still needed: (T-a) h ∈ H (interior output) and (R-b). The scope is k = 0 / even k only (Referee 207). The
odd-k functional of 213 §1 has the extra factor e^{λs} with Re λ < 0, which enters Step 3 as an extra decreasing factor, so Lemma 1 carries over
verbatim to the coherent odd-k C_coh (the flux mode n = 0 included). This has not been computed here.

## 2. C_u^W with the cylinder. Status: **C_u^{W,cyl}(200) ≈ 61 (IND), unchanged: the wall correction is ≤ 7e-4 at the sup point.** Structure PROVED.
Setting (213 §3.3): Lω₀ = ∇·g on 1 ≤ r ≤ R₀, data in 1 ≤ |y| ≤ R₀, G = sup W²|g|. The whole-plane velocity is u_wp = H∗g, with H exact:
H = [[−Ψ₁₂, −Ψ₂₂], [Ψ₁₁, Ψ₁₂]], Ψ₁₁ = ∂₁E + ν∂₁Φ, Ψ₁₂ = ∂₂E + ν∂₂Φ, Ψ₂₂ = Φ − Ψ₁₁ (ASM_N57V §1).
**Decomposition (no penetration at r = 1).** u₀ − e₁ = u_wp + ∇φ_g + ∇(x₁/r²) + (Γ/2π)x^⊥/r², where
- ∇(x₁/r²) is the potential dipole, g-independent. It gives (e₁ + ∇(x₁/r²))·n = 0 on r = 1.
- φ_g is harmonic in r > 1 with ∂_rφ_g = f := −u_wp·n on r = 1 and ∇φ_g → 0. We have ∫f = 0 because div u_wp = 0 in the disc.
- **Γ = 0 in Fix(S) [PROVED]:** u₁ is even and u₂ odd under y ↦ −y, so ∮u·dl = ∫(−u₁sinθ + u₂cosθ)dθ = 0. Outside Fix(S), Γ comes from no-slip/Kelvin and is not in this operator.

**Bounds on ∇φ_g.**
- (far) Write f = Σ_{m≥1}(a_m cos mθ + b_m sin mθ). Then |∇φ_g(x)| ≤ Σ(a_m²+b_m²)^{½}r^{−m−1} ≤ **√2·F/(r√(r²−1))**, with F := sup_{r=1}|f|
  (Cauchy–Schwarz and Parseval) [PROVED].
- (near) |∇φ_g| is subharmonic and vanishes at ∞, so sup_{r≥1}|∇φ_g| = sup_{r=1}(f² + (𝓗f)²)^{½} ≤ A·G, with
  A := sup_θ ∫(|ξ·H(ξ−y)| + |T_θ(y)|)W(y)⁻²dy, where T_θ is the conjugate function in θ. [PROVED structure]
- (affine) sup_{r≥1} W|∇(x₁/r²)| = sup W/r² = **√6 = 2.449**, at (−1, 0). At (199, 0) it is 3.6e-4. [PROVED]

Numbers (`cyl.py`, FFT conjugate function, per unit G, IND):
| grid (NT, r₀, NA) | F = sup\|u_wp·n\| | sup\|𝓗f\| | A | sup_{r=1}\|u_wp\| | max_{r=1} W(\|u_wp\|+\|f\|+\|𝓗f\|) |
|---|---|---|---|---|---|
| 512, 1e-2, 360 | 1.3809 | 1.3356 | 2.716 | 1.390 | — |
| 1024, 3e-3, 720 | **1.3827** | **1.3378** | **2.721** | 1.392 | **7.80** (θ = π) |

Weighted correction sup_r W_max(r)·min(A, √2F/(r√(r²−1))) with W_max² = (1+r)(1+2r):
| r | 1 → 1.17 (max) | 1.5 | 2 | 5 | 20 | 60 | 199 (axis, W = √200) |
|---|---|---|---|---|---|---|---|
| ≤ | 6.66 → **7.33** | 3.69 | 2.19 | 0.65 | 0.14 | 0.047 | **7.0e-4** |

**Assembly.** The sup of 213 is at the wake end (199, 0), where the correction is ≤ 7e-4·G (plus 3.6e-4 affine). At r ≤ 60 the uncorrected value
is ≤ 32.8 (213 table), so the corrected value is ≤ 32.8 + 7.33 < 60.9. At r = 1 the directly computed total is 7.8. Hence
  **C_u^{W,cyl}(200) = 60.9 (+7e-4) with 213's |H|_op kernel bound; 55.73 (+7e-4) with the exact kernel** (`cuw_exact.py`; the maximising direction is
  the Φ row; 51.50 at (170, 0), 42.40 at (120, 0); IND).
  **sup_{1≤r≤R₀} W|u₀ − e₁| ≤ max(2.449 + 40.2·G [r ≤ 60], 3.6e-4 + 60.95·G [r ≥ 60])**, which is ≤ 2.449 + 61·G in all cases (IND constants).

**Status / what remains.**
| piece | status |
|---|---|
| decomposition, Γ = 0 in Fix(S), dipole √6, far bound √2F/(r√(r²−1)), max principle | PROVED |
| F = 1.383, A = 2.72, near-wall 7.8 | IND (float, log-singular quadrature, 2 grids agree to 0.2%) |
| C_u^{W,cyl}(200) ≈ 61 (bound kernel) / 55.7 (exact kernel) | IND. The wall correction does not change it: only F enters at the sup point, with weight 5e-4 |
| arb version of the 213 whole-plane sup (the 61 itself) | OPEN; still the binding item. It is a 2-D weighted integral with explicit kernel bounds and belongs in the same arb style as §1 (POD not needed per point; the x-sup needs a Lipschitz-in-x argument) |
| wall vorticity (no-slip boundary layer, D row) and the potential-flow term in the convection (mean-flow block) | MISSING, as in ASM_N57 §5.4–5.5. Both belong to the DtN interior certificate, not to this kernel |

## Summary
| item | status | key numbers |
|---|---|---|
| 1 C_free | **CLOSED (arb)** | closed form via Fourier(Cauchy) × Fourier(Hermite); Lemma 1: sup over z₁ ≤ R₀ is at contact (PROVED); Lemma 2: U_n ~ n^{-5/4}, within 4–8% of b_n; **C_free ∈ [0.032336, 0.032565]**; C_tr 0.0334; E_int 3.04·Lip_int (verdict unchanged) |
| 2 C_u^W + cylinder | **IND** (structure PROVED) | Γ = 0 in Fix(S); dipole √6 = 2.449 (at (−1,0)); wall correction ≤ 7.33·G near the wall, ≤ 7e-4·G at the sup point; **C_u^{W,cyl}(200) ≈ 61** (55.7 exact kernel); sup W\|u₀−e₁\| ≤ 2.449 + 61·G |

## Referee 218/219/220/221 (item 220)
- Step 1: −i∫₀^∞e^{−ts̃+it a}dt = 1/(a + i s̃), s̃ > 0 CHECKED. Step 2: FT of He_n e^{−ξ²/2} with e^{ikξ} is √(2π)(ik)^n e^{−k²/2} CHECKED; F_n ∝ iⁿκⁿe^{−κ²} consistent with e_n ∝ ∂ⁿG.
- Lemma 1: at z = (R₀,0) the integrand phase is constant in (s,t) (t, c > 0), so the triangle inequality is an equality there and |b_n(z)| ≤ |b_n(R₀,0)| on z₁ ≤ R₀; Frobenius ≥ σ_max with equality at rank 1. **ACCEPTED (proof).** Caveat: domain of 207's sup must be ⊆ {z₁ ≤ R₀} — it is (interior).
- Lemma 2: bounds x⁻¹ ≤ R₀⁻¹, ln(1+t) ≥ t/(1+t), Jensen on concave u/(u+k) under the probability uⁿe^{−u²}/(Γ((n+1)/2)/2), Wendel ū ≤ √(n/2) CHECKED. **ACCEPTED.**
- Certificate: rerun at (41, 600) reproduces [0.031507, 0.032766] exactly (0 s). The (481, 4500) run not repeated (168 s); monotone upper/lower-sum structure sound. **CLOSED (arb) ACCEPTED**, C_free ≤ 0.03257.
- C_u^W: decomposition, Γ = 0 in Fix(S), dipole √6, far bound, subharmonic max principle ACCEPTED; numbers IND; the 61 itself still not arb. **IND, as labelled.**

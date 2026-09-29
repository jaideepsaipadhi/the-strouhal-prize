# MID_K0GRAD — k=0 gradient outputs W²|∇ω| and W|∇ψ| (mid_k0grad_, round 1, awaiting referee)
This item closes ASM_K0N §6 / asm-k0n-farsum caveat C3 (the "W²|∇ω| BLOCKED, W|∇ψ| MISSING" rows).
Method: pure mathematics. The only computation was mid_k0grad_consts.py (under 5 s, float). It evaluates the formulas below and runs three sanity checks. Nothing is proposed for MORNING_RUNS.
Notation follows ASM_N57/K0N/K0O/K0F:
- a = 1/(2ν) = 12.5, b = a/4, ζ = a|z|.
- d(z) = |z| − z₁, W(x)² = (1+|x|)(1+d(x)), ρ = |x| ≥ R ≥ 1.
- Φ = (a/π)e^{az₁}K₀(a|z|), and C_Φ = 18.195 (ASM_N57 §1).
- The model problem is Lω = ∂₁ω − νΔω = f = ∇·g on the whole plane (same scope as K0N/K0F: no cylinder), with −Δψ = ω and ∇ψ → 0.
- κ_n(ζ) := e^ζK_n(ζ).

## 0. The targets as literally posed are FALSE; the correct data norms
Two of the proposed data norms cannot work, for different reasons.
- **W²|∇ω| from sup W²|g| alone is false.** ASM_N57 §3 already proved this (local Calderón–Zygmund term, plus a wake log). Sup W³ bounds on g itself do not repair the local CZ obstruction.
- **W|∇ψ| from sup W²|g| is false. [PROVED, new]** The kernel of g ↦ ∇ψ is ∇²Ψ (§3), which has a non-wake Laplace part z_j/(2π|z|²) ~ |z|⁻¹. This is the potential "source" of a net Oseen force. Take g = e₂·W⁻² on the wake box {1 < y₁ < εL, |y₂| < √y₁}. It has mass ∫g₂ ≥ c√(εL). At x = (0, L), W(x) ≈ L and Ψ₁₂(x−y) = 1/(2πL) + O(εL⁻¹), while the wake parts are O(e^{−aL/2}). So W|∂₁ψ(x)| ≳ (1−Cε)c√(εL)/(2π) → ∞.
  With sup W³|g| data the same box gives a mass ~ log L, so the output grows ~ log L. That is also false.
  (ASM_N57 §4 took the potential part to be (1+|z|)⁻², which is wrong, since g has nonzero net force.)

The data norms used below are:
- G := sup W²|g| (the existing Y₀ norm);
- F := sup W³|∇·g|, for the ∇ω output;
- V := sup (1+|y|)W(y)²|g(y)| ≤ sup W⁴|g|, for the ∇ψ output.

For the actual k=0 ← k=±1 coupling g = v̄₁ω_h + hω̄₁ (ASM_K0N §5) we have V ≤ sup W⁴|g| ≤ 2a₁‖h‖_X, so V is available for free. F needs W-weighted ∇ω_k in the k≠0 X, through ∇·g = v̄₁·∇ω_h + h·∇ω̄₁. That is an interface item for asm_.

## 1. Hessian of Φ [PROVED; formula confirmed by finite differences to 1e-6]
Write c = cosθ, s = sinθ, η = d/|z| = 1−c, δ = K₁−K₀, and u = e^{az₁}. Then
- ∂₁₁Φ = (a³/π)u[K₀η² − 2cδ + (K₁/ζ)(2c²−1)],
- ∂₁₂Φ = (a³/π)u·s[−ηK₀ − δ + 2cK₁/ζ],
- ∂₂₂Φ = (a³/π)u[s²K₀ + (K₁/ζ)(2s²−1)].
(Check: the trace equals 2a∂₁Φ, i.e. ΔΦ = ∂₁Φ/ν, which is the Oseen equation away from 0.)

Inputs:
- κ₀ ≤ √(π/2ζ), from √(t²−1) ≥ √(2(t−1)).
- κ₁ ≤ √(π/2ζ) + 1/ζ (N57).
- **New:** e^ζδ ≤ √(π/8)ζ^{−3/2}. This comes from δ = ∫₁^∞e^{−ζt}√((t−1)/(t+1))dt ≤ ∫e^{−ζt}√((t−1)/2)dt. It sharpens the N57 bound 1/ζ.
- s² ≤ 2η and |s| ≤ √(2t/ζ), with t := ad.
- The operator norm is at most |H₁₁| + |H₁₂| + |H₂₂| (max row sum).

Then, with sup e^{−t/2}t = 2/e, sup e^{−t/2}t² = 16/e² and sup e^{−t/2}t^{3/2} = (3/e)^{3/2}, for |z| ≥ ζ₀/a:

  **‖∇²Φ(z)‖ ≤ C₂ e^{−ad(z)/2}|z|^{−3/2}**, where C₂ = a^{3/2}M(ζ₀)/π and
  M(ζ₀) = √(π/2)[16/(e²ζ₀) + 4/e + √(2/ζ₀)(3/e)^{3/2}] + √(π/8)[2 + √(2/(eζ₀))] + (√(π/2) + ζ₀^{−1/2})[2 + 2√(2/(eζ₀))].

Values:
| R | ζ₀ = aR/2 | M | C₂ |
|---|---|---|---|
| 200 | 1250 | 5.7985 | 81.57 |
| 1 | 6.25 | — | 126.75 |

Sanity grid (float): the true sup of ‖∇²Φ‖|z|^{3/2}e^{ad/2} over |z| ≥ 100 is 20.2, and over |z| ≥ 0.5 it is 23.3. The bound is valid and about 4× loose. [ESTIMATE of the looseness]

*Provenance note (mid-k0grad-cite):* the figures 20.2 and 23.3 come from mid_k0gradfix_grid.py. That script is a float (non-interval) grid capped at r = 1e5, so both figures are float estimates over |z| ≤ 1e5 and not rigorous sups. The earlier sanity output of mid_k0grad_consts.py is NaN and is void. No claim depends on it.

## 2. Theorem G (∇ω output) [PROVED, explicit]
Assume g ∈ C¹ with G, F < ∞. For every |x| = ρ ≥ R ≥ 1:

  **W(x)²|∇ω(x)| ≤ K_F(R)·F + (K_B + J_N(R))·G.**

Proof. We have ∇ω = ∇Φ * f. Split the data at |y| = ρ/2.
- **(F′) The part |y| ≥ ρ/2, using f.**
  - By T1, (1+d(x))(1+d(y))^{−3/2} ≤ 1+d(z), and (1+s)e^{−as/4} ≤ 1 for a ≥ 4. The integrand is therefore ≤ C_Φ(1+ρ)(1+|y|)^{−3/2}e^{−bd(z)}/|z|.
  - Sum over the dyadic shells 2^{j−1}ρ ≤ |y| < 2^jρ using T2. The j=0 term is ≤ 4·2π√(π/2b), and the j≥1 terms sum to ≤ 4(1+1/ρ)·2π√(π/2b).
  - Result: **K_F = 2πC_Φ√(π/(2b))(8 + 4/R)**.
- **Boundary term of the integration by parts on |y| = ρ/2.**
  - W(x)²W(y)^{−2} ≤ (1+ρ)(1+d(z))/(1+|y|), and |z| ≥ ρ/2.
  - Result: **K_B = 2πC_Φ(1+ρ)/(1+ρ/2) ≤ 4πC_Φ**.
- **(N′) The part |y| < ρ/2, using g against ∇²Φ.**
  - Here |z| ∈ [ρ/2, 3ρ/2] and ζ ≥ aR/2.
  - Key new geometric inequality, valid for |y| ≤ ρ/2:
    1 + d(x) ≤ 1 + (4|y|/ρ)d(y) + c·d(z), with c = 6 if x₁ ≥ 0.
    - Proof for x₁ ≥ 0: d(x) ≤ x₂²/ρ, x₂² ≤ 2y₂² + 2z₂², y₂² ≤ 2|y|d(y), and z₂² ≤ 2|z|d(z) ≤ 3ρd(z).
    - If x₁ < 0, then d(z) ≥ (1−√3/2)ρ/3 on all of N′ (split into z₁ ≤ 0 and z₁ > 0), so (1+d(x))e^{−ad(z)/4} ≤ M₋(R) := sup_{ρ≥R}(1+2ρ)e^{−a(1−√3/2)ρ/12}.
    - This inequality is what removes the log that the plain T1 absorption produces. The factor (1+d(y))⁻¹ is not lost near the origin.
  - It gives (1+d(x))W(y)^{−2}e^{−ad(z)/2} ≤ M_z e^{−bd(z)}W(y)^{−2} + (4/ρ)e^{−2bd(z)}, where M_z = max(sup(1+6s)e^{−bs}, M₋(R)) = max(1.1891, M₋).
  - The first term is handled exactly as in ASM_K0F §3 (rearrangement; W⁻² ≤ (1+|y|)⁻¹(1+d)^{−1/2}) and gives ≤ 2√2√(3ρ/b)·I(T), where T = b/6 + b/(3R).
  - The second term uses ∫_{|z|<L}e^{−βd} ≤ 2π√(π/8β)(2/3)L^{3/2}.
  - Result: **J_N = C₂·2√2(1+1/R)·κ_N**, with κ_N = M_z·2√2√(3/b)·I(T) + (16π/3)(3/2)^{3/2}√(π/(16b)).
- **Hand bound for I(T) = ∫₀^T t^{−1/2}e^tK₀(t)dt.** This closes the referee note on asm-k0n-farsum.
  - e^tK₀(t) = ∫₀^∞e^{−tu}(u(u+2))^{−1/2}du ≤ √2 + E₁(t) ≤ √2 + t − ln t, using A&S 5.1.20.
  - Hence **I(T) ≤ √T(2√2 + 4 − 2 ln T + 2T/3)**. This is 6.139 against a quadrature value of 4.479 at R = 200. ∎

Numbers:
| R | K_F | K_B | J_N | total |
|---|---|---|---|---|
| 200 | 650.1 | 228.6 | 6479 | **sup_{r≥R} W²\|∇ω\| ≤ 650·F + 6708·G** |
| 50 | 654.9 | — | — | 655·F + 7077·G |
| 1 | — | — | — | 973·F + 9.82e4·G (the x₁<0 branch M₋ = 5.65 dominates) |

Why this does not contradict N57 §3: the wake-log counterexample there has W³|∇·g| ~ L^{1/2}s^{−1/2}, which is unbounded, so it is excluded by F < ∞.

## 3. Theorem P (∇ψ output) [PROVED, explicit]
Define Ψ by Ψ̂ = −Φ̂/|ξ|². Only ∇²Ψ is needed, and its symbol ξξΦ̂/|ξ|² is locally integrable. Partial fractions give iξ₁Ψ̂ = −|ξ|^{−2} + νΦ̂, so
- Ψ₁ⱼ = z_j/(2π|z|²) + ν∂ⱼΦ,
- Ψ₂₂ = Φ − Ψ₁₁,
- ∂_kψ = −(Ψ_{kj} * g_j).

Therefore ‖∇²Ψ(z)‖ ≤ λ/|z| + |Φ(z)|, with λ = √5/(2π) + √5νC_Φ = 1.9833.

For every |x| = ρ ≥ R ≥ 1: **W(x)|∇ψ(x)| ≤ C_ψ(R)·V**, where C_ψ = λP₁ + P₂ᵢₙ + P₂ₒᵤₜ and
- **P₁ = π³(1+1/R) + 16√2π(2+1/R).**
  - Uses W(x) ≤ √2(1+ρ).
  - Inner part: ∫_{ℝ²}(1+|y|)^{−2}(1+d)^{−1} ≤ (π²/√2)B(3/2,1/2) = π³/(2√2).
  - Outer part: dyadic shells with ∫_{|z|<L}|z|⁻¹ = 2πL.
- **P₂ᵢₙ = √(a/π)·(3/2)π²2^{3/4}·√(1+1/R).**
  - Uses T1 and √(1+d)e^{−ad} ≤ e^{−ad/2}.
  - Uses κ₀ ≤ √(π/(aρ)) on |z| ≥ ρ/2.
  - Uses ∫_{|y|=r}(1+d)^{−1/2} ≤ √2π√r·asinh√(2r) ≤ 2π2^{1/4}r^{3/4}, together with ∫(1+r)^{−2}r^{3/4} = 3π√2/4.
- **P₂ₒᵤₜ = 4π/√(1+R/2) + 4√2π√(1+R)/R.**
  - Uses ∫_{|z|<L}(a/π)e^{−ad/2}κ₀ ≤ πL/√2, plus dyadic shells.

Numbers:
| R | P₁ | P₂ᵢₙ | P₂ₒᵤₜ | C_ψ |
|---|---|---|---|---|
| 200 | 173.7 | 49.8 | 2.51 | **396.8** |
| 50 | — | — | — | 402.7 |
| 1 | — | — | — | 651.6 |

The Laplace (potential-source) tail dominates: λP₁ = 344.

Coupling: sup W|∇ψ₀| ≤ 396.8·2a₁(R)‖h‖_X at R = 200. Unlike the W|ω| row, this row has no 1/(1+R) gain.

## 4. Verified vs estimated
- VERIFIED by proof: every inequality in §§1–3. The constants are closed-form (see the formulas above) and their evaluation is reproducible with mid_k0grad_consts.py.
- Float checks only, not interval arithmetic:
  - the Hessian formula, against finite differences;
  - C₂ against the true grid sup (about 4× loose);
  - I(T) hand bound (6.14) against quadrature (4.48).
  - Provenance: the C₂ grid figures (20.2 and 23.3) come from mid_k0gradfix_grid.py (float, r capped at 1e5). The old sanity output of mid_k0grad_consts.py is NaN and void.
- ESTIMATED: the overall looseness is probably ≥ 10× (C_Φ is about 3.4× loose, C₂ about 4×, plus the rearrangement and square enlargement). None of this looseness is used in any claim.
- Side finding (minor error in ASM_K0F §2): the claim (1+ρ)/(1+2^{j−1}ρ) ≤ 2^{1−j} fails for j ≥ 2. The correct bound is 2^{1−j}(1+1/ρ). The fix multiplies the j ≥ 2 part of C_F by at most 1+1/R, which is 1.005 at R = 200.

## 5. What remains
1. Interface. X₀ closure needs the data norms F (for ∇ω) and V (for ∇ψ), not G alone.
   - V ≤ 2a₁‖h‖ is immediate.
   - F needs a W^q|∇ω_k| component in the k≠0 X (q = 2 with W|v̄₁|, i.e. W³|v·∇ω|). asm_ has to confirm that such a component exists or add it. Otherwise use the R-a (Hölder) route.
2. Scope: whole-plane kernel only. The cylinder and DtN corrections and the mean-flow Neumann series are open, the same as for K0N/K0F.
3. The Ŵ-cap redo is open (K0O §5).
4. For interval certification, all constants are elementary closed forms. The only non-elementary input, I(T), now has a hand bound.

# 276. The E_ee^tail flux slot on r ≥ 50: a weighted-L⁴ flux class on the leakage band; 105 split at ρ_b

**v68 (316): production edge is DTN (311). Rerun `sweep276.py` (DTN row default): K* = 1.5175·10⁶ (W2) / 2.3658·10⁶ (W0). At K*: C₄ 0.6542 / 0.5834, dw_loc 0.3598 / 0.3167 λ_𝒪; flux slot (θ_𝒪 = 1) 1.198e-4 / 9.59e-5; Δw_tot 0.1440 / 0.1268. Tables below are the 0F (v66) values. K ≥ 7680 validity unaffected.**

Inputs: 260 (§2.3–2.5 and its Referee), 249, 241 §2, 231 §2 (X_A = G3 on R², U♭), 209 §1 (G3: T = ‖∂_τu₂‖, Y = ‖∇u₂‖_{1/2}, ‖u₂‖ ≤ T/K, ‖∇u₂‖ ≤ K^{−1/2}Y per unit B), 12 (W, n(·), Theorem N, W1 submultiplicativity), 83 (SPLIT, Lemma 83-I), 105 §2/§4.
Convention: C² cut. Ω = 0.4355, ν = 2/65, J = 16. Harmonic weights as in 260 §2.3 (w_{k′}/w_k ≤ 1 for the band output k′ ∈ [K−J, K) against the tail input |k| ≥ K).

New scripts (scripts/), all `OMP_NUM_THREADS=1`:
- `lamw276.py [RMIN RMAX NR]`: grid sups Σ_{j≠0} sup W|U_j| and Σ sup W²|U_j| of the orbit (pol_k16). Float, IND. 30–60 s per range.
- `flux276.py K…`: the kernel constants C₄(k), q₁(k) of Lemma 276.1. Closed forms, scipy quadrature. < 1 s per K.
- `sweep276.py [Λ_W1=1.93] [θ_𝒪=1]`: sweep260 plus the flux slot. 5 s.

## 0. Verdict
| item | result | status |
|---|---|---|
| Hint route "flux slot = bounded functional of u₂ in L²/H¹" | **Impossible.** n(·) is a weighted-sup norm, not a linear functional. A translated H¹-normalised bump in u₂ drives n(z) → ∞ (§1.1) | **REFUTED** |
| 260 route (i): sup-level u₂ + sup W²\|Ũ\| | Needs Λ_W2 := Σ_j sup_{r≥45} W²\|U_j\|. That is **infinite** for the street: W\|U₁\| ≈ 0.67–0.87 off-wake, so W²\|U₁\| ~ W. Float values: 11.0 / 18.1 / 31.9 / 52.3 on [45,55] / [55,70] / [70,85] / [85,100] (§1.2) | **DEAD** |
| 260 route (ii): L² slot on the band | Unweighted: X cannot map it to N (§1.3). Weighted L²: ∇E_λ ~ 1/(2πνr) is not in L²_loc, so the pairing fails | **DEAD as stated** |
| **Route (iii), adopted:** flux class f = ∇·G on the band with slot s(G) = [C₄(k)‖WG‖_{L⁴} + θ_𝒪(2/ν)‖∇·G‖_{L²}]/M₀ | Lemma 276.1 (kernel), 276.2 (the extra slot is harmless) and 276.3 (z_K bound). The slot needs only G3's L²/H¹ bounds on u₂ (Ladyzhenskaya), plus Λ_W1 := Σ_j sup_{r≥45} W\|U_j\| | **PROVED** (structure) |
| C₄(K−J) (the X-side constant) | **0.6687 at K* = 1.394·10⁶ (W2); 0.5965 at 2.170·10⁶ (W0)** [v68 DTN: 0.6542 at 1.5175·10⁶ / 0.5834 at 2.3658·10⁶]; q₁ = 0.0175 / 0.0140 | **CLOSED (IND)**: exact closed forms, float quadrature |
| Λ_W1 on [45, 100] | **1.93** (grid max 1.921, [45,55]) | **IND** (pol_k16 grid); r ≥ 100: assumption **S1W** |
| Flux slot Δw at K* | **1.25·10⁻⁴ (W2) / 1.00·10⁻⁴ (W0)** [v68 DTN: 1.198·10⁻⁴ / 9.59·10⁻⁵] at M₀ = 2.49·10³, θ_𝒪 = 1. Stress case M₀ = 1: 0.311 / 0.249 | **REDUCED** (IND constants, S1W, θ_𝒪) |
| Total Δw_ee^tail at K* (λ_𝒪 = 0.4) | **0.1529 (W2) / 0.1346 (W0)** [v68 DTN: 0.1440 / 0.1268]: loc 0.3819 λ_𝒪 / 0.3363 λ_𝒪 plus flux | REDUCED |
| Exterior K* (x·y ≤ 2.5) | **1.394·10⁶ (W2) / 2.170·10⁶ (W0), unchanged.** [v68 DTN: 1.5175·10⁶ / 2.3658·10⁶] The slot is e-row only; the c-row of z_K·1_{r≥ρ_b} is 260's c_ee | REDUCED (as in 260) |
| 105: split z_K at ρ_b | Edited, 3 lines; backup `105_PARAMETRIX.md.bak_v60` (§4) | **DONE** |

## 1. Why the listed routes fail
### 1.1 Bounded-functional route (REFUTED)
- n(f) = inf{sup W²|G| + sup W|m|} is a norm of sup type. It is not a linear functional, so no trace or averaging identity applies.
- Lower bound. Test f = ∇·G against φ = x_i e_j·ζ, where ζ is a unit cutoff around a point at distance R. This gives |∫G_ij| ≤ n(f)·∫W⁻²|∇φ| ≲ n(f)/R².
- Take u₂ to be a bump of scale ε and amplitude a, so that ‖∇u₂‖ ~ a and ‖u₂‖ ~ aε. With |Ũ| ~ c/R off-wake (§1.2):
  - ∫G ~ ε²a·c/R;
  - hence n ≳ ε²a·c·R, which tends to ∞ as R → ∞ at fixed H¹ norm.
- So no bound of n(z_K) by ‖u₂‖_{H¹} (or by ‖u₂‖_∞) exists. Some **weighted** information is required, either on u₂ or on the slot. Route (iii) puts the weight on the slot's pairing with Ũ, and only L⁴ of u₂ is needed.

### 1.2 Route (i) (DEAD): `lamw276.py`, pol_k16, NR = 6, 1024 angles
| r-range | Λ₀ (grid) | Λ_W1 = Σ sup W\|U_j\| | Λ_W2 = Σ sup W²\|U_j\| | sup W²\|U₁\| (at r) |
|---|---|---|---|---|
| [45, 55] | 0.2818 | **1.921** | 25.6 | 11.0 (53.5) |
| [55, 70] | 0.2350 | 1.795 | 41.4 | 18.1 (67.5) |
| [70, 85] | 0.1754 | 1.546 | 68.2 | 31.9 (80) |
| [85, 100] | 0.1371 | 1.352 | 105.7 | 52.3 (95) |

- W|U_j| is bounded and decreasing. It is the quantity already required by x̄ ∈ X_e, since N(v̄_j) < ∞.
- W²|U_j| grows at least like W. The sup is lateral, at θ ≈ 1.5–2.0 or 4.4–4.8, where U₁ ~ r⁻¹ and W ~ r.
- Route (i)'s pairing sup W²|Ũ|·‖u₂‖_∞ is therefore infinite, whatever the sup bound on u₂ is.
- The only sup-level alternative is N(u₂) = sup W|u₂|. That needs a weighted G3, with a nonlocal pressure pairing; it is not in the chain.

### 1.3 Route (ii) (DEAD as stated)
- **Unweighted L² data.** X's output norm is N = sup W|u|. An L² datum translated to distance R gives an output of size ~R, so no bound exists.
- **Weighted L² on flux data G.** The kernel is u = (∇E_λ) ∗ G with |∇E_λ| ~ 1/(2πνr) at 0, and ∇E_λ ∉ L²_loc.
- **Weighted L² on Leray-projected data.** W² ~ r² off-wake is not an A₂ weight on R², so P is not bounded there.
- The fix is to change the exponent pair. G goes in L⁴ and the kernel in L^{4/3}. Both ends then converge: |∇E| ~ r⁻¹ at 0, and W|∇E| ≲ r⁻² at ∞. This gives route (iii).

## 2. Route (iii)
### 2.1 Lemma 276.1 (weighted-L⁴ flux data) [PROVED; constants IND]
**Setting.** k ≠ 0, λ = ikΩ, q = (λ/ν)^{1/2} with Re q > 0. G is a 2×2 field with ‖WG‖_{L⁴(R²)} < ∞ and ∇·G ∈ L². The Oseen solution is (λ + ∂₁ − νΔ)u + ∇p = ∇·G on R².

**Claim.** If q₁(k) < 1, the unique solution with N(u) < ∞ (i.e. X's output, 12 uniqueness) satisfies
  **sup_{R²} W|u| ≤ C₄(k)‖WG‖_{L⁴},  C₄ := C₄^St/(1 − q₁),  and ‖u‖_{H²(R²)} ≤ (2/ν)‖∇·G‖_{L²}.**

*Proof.*
1. **Stokes-resolvent kernel.** (λ − νΔ)⁻¹P has kernel E = A·I + B·n⊗n, where
   - G_λ = K₀(qr)/(2πν) and H = Δ⁻¹G_λ, with H′ = (1/r − qK₁(qr))/(2πνq²);
   - A = c(q²K₀ − r⁻² + qK₁/r) and B = c(2r⁻² − 2qK₁/r − q²K₀), with c = 1/(2πλ).
   - Check: (rK₁(qr))′ = −qrK₀ gives ΔH = G_λ.
2. **Its gradient.** ∂_kE_ij = A′n_kδ_ij + B′n_kn_in_j + (B/r)(δ_ikn_j + δ_jkn_i − 2n_in_jn_k), with
   - A′ = c(−q³K₁ + 2r⁻³ − q²K₀/r − 2qK₁/r²);
   - B′ = c(−4r⁻³ + 2q²K₀/r + 4qK₁/r² + q³K₁);
   - |∇E|²_F = |A′+B′|² + |A′|² + 2|B/r|², which depends on r only.
   - Asymptotics (checked numerically): r|∇E| → 1/(2πν) = 5.172 at 0, and r³|∇E|/|c| → 4 at ∞.
3. **Weighted bound for the Stokes part.** u^St = (∇E) ∗ G. By W(x) ≤ W(y)W(x−y) (12 W1) and Hölder,
   W|u^St| ≤ ‖W∇E‖_{L^{4/3}}‖WG‖_{L⁴}.
   Use W(z) ≤ W̄(r) := ((1+r)(1+2r))^{1/2} (from s ≤ 2r). Then
   C₄^St := (∫(W̄|∇E|_F)^{4/3}2πr dr)^{3/4}.
   The integrand is ~r^{−1/3} at 0 and ~r^{−5/3} at ∞, so it converges. The tail beyond r = 10⁹ is added in closed form.
4. **Drift.** ∂₁u is divergence-free, so its Leray part is itself and only the scalar kernel acts:
   - u = u^St − (∂₁G_λ) ∗ u;
   - sup W|(∂₁G_λ) ∗ u| ≤ q₁ sup W|u|, with q₁ := ∫W̄|qK₁(qr)|/(2πν)·2πr dr.
   - The Neumann series converges in {sup W|u| < ∞, div u = 0}. Its limit solves Oseen distributionally, and it is X's output by 12's uniqueness.
5. **H² bound.** The symbol is (1+|ξ|²)|P/(λ + iξ₁ + ν|ξ|²)|.
   - For |ξ| ≥ 1 it is ≤ 2/ν, since |m| ≥ ν|ξ|².
   - For |ξ| < 1 it is ≤ 2/(|k|Ω − 1).
   - The sup is 2/ν for |k|Ω ≥ 2. ∎

`flux276.py` (float quadrature, closed-form integrands; IND):
| K (k′ = K−16) | 7680 | 1.23·10⁵ | 10⁶ | **1.394·10⁶** | **2.170·10⁶** | 10⁷ | 10⁸ |
|---|---|---|---|---|---|---|---|
| \|q\| | 329 | 1319 | 3762 | 4442 | 5542 | 11897 | 37621 |
| C₄^St | 2.430 | 1.207 | 0.7140 | 0.6570 | 0.5881 | 0.4013 | 0.2256 |
| q₁ | 0.238 | 0.059 | 0.0207 | 0.0175 | 0.0140 | 0.0065 | 0.0021 |
| **C₄** | 3.189 | 1.283 | 0.7291 | **0.6687** | **0.5965** | 0.4040 | 0.2261 |

- Scaling: C₄^St ∝ |q|^{−1/2}. Numerically this holds to 3 digits (0.714·(3762/11897)^{1/2} = 0.401).
- At K = 120, q₁ = 2.17 > 1 and the lemma does not apply. **Validity: K ≥ 7680**, which covers the band at every K* here.

### 2.2 Lemma 276.2 (the slot extension) [PROVED]
**Definition.** On harmonics 7680 ≤ |k| < K only, add one more class to 105's Y_e inf-decomposition:
  f^{(4)} = ∇·G,  s_k(G) := [C₄(k)‖WG‖_{L⁴} + θ_𝒪(2/ν)‖∇·G‖_{L²}]/M₀.
These are aggregated with the SPLIT weights (ℓ², w_k). M₀ := 2.49·10³, which is ≤ the chain's M = max(C_flux, sup μ̄_k, 2.49·10³) by definition (83 Lemma 83-I).

**Claims.**
- (a) ‖X f‖_{X_e} ≤ M‖f‖_{Y_e,new}.
  - The N part is ≤ C₄‖WG‖ by Lemma 276.1.
  - The θ_𝒪H²(𝒪) part is ≤ θ_𝒪(2/ν)‖∇·G‖ by Lemma 276.1.
  - The other classes are handled by Theorem N/REG-𝒪 as before, and X is linear (Lemma 83-I is per harmonic).
  - So ‖A‖ is unchanged.
- (b) Every other quantity is unchanged or smaller.
  - Y₀, Z₂ and each block bound: Y_e's norm is an inf over decompositions, so adding a class only lowers ‖·‖_{Y_e}.
  - Output side: every block with Y_e input (E_ce, E_ee, E_Ω, z_ee through Lemma Q′×‖X‖, z_ce through REG-𝒪) depends on y only through X's output, which (a) bounds.
  - The tail input QΠ₂y (|k| ≥ K, measured in L²) is untouched, because the slot lives on |k| < K.
- (c) Lemma 105-K is unaffected: s(G) = 0 forces G = 0.
- The slot is a design choice. Its "cheapness" (1/M₀) is exactly the statement that X smooths these data by the factor C₄ ≪ M. ∎

### 2.3 Lemma 276.3 (z_K on r ≥ 50 in the slot) [PROVED]
- Setup:
  - z_K = (1−Q)∇·G_K, with G_K := Ũ⊗u₂ + u₂⊗Ũ; both fields are div-free, χ₂ = 1 there, and (1−Q) commutes with ∇·.
  - Take η radial and linear on [45, 50], with η = 0 below 45 and η = 1 above 50.
- Then 260 §2.1(b)'s representative of Π₂(z_K·1_{r≥ρ_b}) splits as:
  - **loc part:** (1−η)z_K·1_{r≥ρ_b} + ramp pieces (260) + G_K∇η, all supported in [ρ_a, 50] ⊂ 𝒪;
  - **new-slot part:** ∇·(ηG_K).
- The loc part costs 260's (‖z_K‖_{[ρ_b,50]} + e_out‖z_K‖) plus the new term ‖G_K∇η‖ ≤ (2/5)Λ₀^{out}T/K.
- Slot bound, per unit B (Λ₀^{out}/Λ₀′^{out} = 0.6507/0.5520 as in 260; Λ_W1 := Σ_{j≠0} sup_{r≥45} W|U_j|):
  - Pointwise: W|G_{k′}|_F ≤ 2Σ_j W|U_j||u_{k′−j}|.
  - Young in ℓ²_{k′} (w_{k′} ≤ w_{k′−j}), then Ladyzhenskaya ‖f‖⁴_{L⁴} ≤ ½‖f‖²‖∇f‖² (applied to |u| by Kato), gives
    **F₄ := ‖WηG‖_{ℓ²L⁴} ≤ 2Λ_W1·2^{−1/4}(TY)^{1/2}K^{−3/4}.**
  - **F₂ := ‖∇·(ηG)‖ ≤ Λ₀^{out}YK^{−1/2} + (Λ₀′^{out} + 0.4Λ₀^{out})T/K.**
  - **Δw_flux = s = [C₄(K−J)F₄ + θ_𝒪(2/ν)F₂]/M₀.**
- Only G3's L²/H¹ bounds on u₂ enter. No sup of u₂ is needed. ∎

## 3. Numbers (`sweep276.py 1.93 1`; C² everywhere + c_ee, pol_k16; float/IND)
| K | T | Y | Δw_loc/λ_𝒪 | C₄ | F₄ | F₂ | **s (M₀ = 2.49e3)** | s (M₀ = 1, stress) | Δw_tot (λ_𝒪 = 0.4) |
|---|---|---|---|---|---|---|---|---|---|
| 7680 | 2.651 | 9.289 | 2.244 | 3.189 | 1.96e-2 | 6.93e-2 | 1.83e-3 | 4.56 | 0.900 |
| 1.23·10⁵ | 2.379 | 8.793 | 0.8033 | 1.283 | 2.26e-3 | 1.63e-2 | 4.28e-4 | 1.06 | 0.322 |
| 10⁶ | 2.325 | 8.692 | 0.4207 | 0.729 | 4.61e-4 | 5.66e-3 | 1.48e-4 | 0.368 | 0.168 |
| **1.394·10⁶ (K* W2)** | 2.320 | 8.684 | **0.3819** | 0.6687 | 3.59e-4 | 4.79e-3 | **1.25e-4** | 0.311 | **0.1529** |
| **2.170·10⁶ (K* W0)** | 2.316 | 8.675 | **0.3363** | 0.5965 | 2.57e-4 | 3.83e-3 | **1.00e-4** | 0.249 | **0.1346** |
| 10⁷ | 2.305 | 8.656 | 0.2197 | 0.404 | 8.15e-5 | 1.78e-3 | 4.65e-5 | 0.116 | 0.0879 |

- K* (x·y ≤ 2.5) is **1.3942·10⁶ (W2) / 2.1702·10⁶ (W0)** (0F; v68 DTN: 1.5175·10⁶ / 2.3658·10⁶), reproduced and unchanged: the flux slot has no c-row.
- The G_K∇η addition to the loc slot is ≤ 1e-6 λ_𝒪 at K*. That is invisible; 260's 0.382 / 0.336 λ_𝒪 is reproduced.
- In s, the θ_𝒪(2/ν)F₂ (H²(𝒪)) term dominates by ×1300 over the C₄F₄ (sup-W) term. **The sup-level part that 260 found OPEN is ≈ 1e-7 at K*.**
- Stress case: even at M₀ = 1, which would need no knowledge of X's norm, the e-row still closes (Δw_tot = 0.153 + 0.311 = 0.46 at K* W2), if θ_𝒪 ≤ 1.

## 4. Edit to 105 (backup `105_PARAMETRIX.md.bak_v60`; `diff` = exactly these 3 lines)
| line | was | now |
|---|---|---|
| 152 (§4 v55 tail blocks) | `E_ee^tail = z_K·1_{r≥ρ_a}  (r ≥ ρ_a; not 0)` | `E_ee^tail = z_K·1_{r≥ρ_b}  (r ≥ ρ_b; not 0)  [v60, 260 §2.5 / 276: disjoint split at ρ_b; was 1_{r≥ρ_a}, which double-counted the ramp [ρ_a, ρ_b]]` |
| 352 (block-map note) | `E_ee = z_K·1_{r≥ρ_a}` | `E_ee = z_K·1_{r≥ρ_b} [v60]` |
| 362 (tail blocks summary) | `E_ee^tail = z_K·1_{r≥ρ_a}` | `E_ee^tail = z_K·1_{r≥ρ_b} [v60: split at ρ_b, 260 §2.5; slots 260 §2.3 + 276]` |

- With E_ce^tail ∋ z_K·1_{r<ρ_b} (unchanged), the split is now exact by linearity. The constants c_z, e_z, c_ee, e_out (260) and this doc's slot all bound these disjoint pieces.
- **Flag, not edited (outside this task's permission):** 105 lines 169–170 split the |k| < K wake term the same way: E_ce ∋ χ₂B_wu₂·1_{r<ρ_b} and E_ee ∋ χ₂B_wu₂·1_{r≥ρ_a}. These overlap on [ρ_a, ρ_b] in the same way and should be 1_{r≥ρ_b} for consistency. It costs nothing, because the overlap only double-counted.
- 105 line 158 ("e-row/Y_e slots of z_K … not yet bounded") is now stale. Pointer: 260 §2.2–2.3 (loc), 276 (flux). It was not rewritten.

## 5. What remains
- **Λ_W1 = 1.93** is an IND grid sup (pol_k16, [45, 100]).
  - POD for the production orbit: `cd scripts; ORBIT=<R200.npz> OMP_NUM_THREADS=1 python3 lamw276.py 45 200 8`.
  - Beyond 200 it is the new assumption **S1W**: Σ_j sup W|U_j| ≤ 1.93. This is the X_e-finiteness of the street (N(v̄_j) < ∞, EXT-XBAR) in quantitative form.
  - Δw_flux is linear in Λ_W1 only through the negligible F₄ term, so even Λ_W1 = 10³ moves s by < 1e-4. **Only finiteness is load-bearing.**
- **C₄, q₁** are float quadrature of exact closed forms (IND). An arb certification with acb Bessel K on the same integrands is script-sized.
- **θ_𝒪** (the X_e H²(𝒪) weight) is not fixed anywhere in the chain. s is linear in it: θ_𝒪 ≤ 10 still gives s ≤ 1.3e-3 at K*.
- **REG-𝒪 / M**: Lemma 276.2 needs M ≥ M₀ = 2.49e3, which holds by 83's definition of M. The stress row (M₀ = 1) shows the result does not hinge on it.
- Lemma 276.2(b) rests on "every Y_e-input block is bounded through X's output". I checked this against 105's §4 table (E_ce, E_ee, E_Ω, z_ce, z_ee rows) but did not re-derive each row.
- The street beyond 200 (S1–S3) and the pol_k16 stand-ins are as in 260. Items 9/11 remain OPEN on 120 ≤ K < 2.17·10⁶ (W0) (v68 DTN: 2.3658·10⁶).

## 6. Status summary
- 260's routes: (i) is **DEAD** (Λ_W2 = ∞); (ii) is **DEAD as stated**; the L²/H¹-functional route is **REFUTED**.
- Route (iii), the weighted-L⁴ flux class: Lemmas 276.1–276.3 are **PROVED**. C₄ is **0.6687 / 0.5965** at K* (IND).
- E_ee^tail flux/Ω slot on r ≥ 50 goes from **OPEN (structural)** to **REDUCED**. Its value at K* is **1.25e-4 / 1.00e-4** (W2/W0; M₀ = 2.49e3, θ_𝒪 = 1). It depends on IND constants, S1W and θ_𝒪.
- Total Δw_ee^tail at K* (λ_𝒪 = 0.4): **0.1529 / 0.1346**.
- K*: **1.394·10⁶ / 2.170·10⁶**, unchanged, **REDUCED**.
- 105's split is now at ρ_b: **DONE** (3 lines). The analogous B_w overlap at 105 lines 169–170 is flagged.

## Referee (v60, hostile)
Checked: 105 diff vs .bak_v60 = exactly 3 lines (152, 352, 362) as stated. Arithmetic: Δw_tot = 0.4·0.3819 + 1.25e-4 = 0.1529 ✓.
| # | point | verdict |
|---|---|---|
| R1 | Refutation of "bounded functional of u₂ in L²/H¹" | Correct in substance (translated bump, n ≳ ε²acR). Minor: n is an inf of sup-norms, so the lower bound needs the dual test for **every** decomposition — the φ-pairing argument does that. Accept. |
| R2 | Route (i) DEAD (Λ_W2 = ∞), route (ii) DEAD as stated | Accept. Λ_W2 growth ~W with lateral U₁ ~ r⁻¹ is the right mechanism; ∇E_λ ∉ L²_loc correct (r⁻¹ in 2-D). |
| R3 | Lemma 276.1 | Kernel/exponents check (r^{−1/3} at 0, r^{−5/3} at ∞ for the 4/3-power integrand). Drift step: u = E∗f − G_λ∗∂₁u, correct because ∂₁u is div-free. Validity K ≥ 7680 (q₁ 0.238) OK; C₄ float quadrature IND. Ladyzhenskaya constant ½ is valid (not sharp). Accept, IND. |
| R4 | **Lemma 276.2(b) — the real gap.** "Adding a class only lowers ‖·‖_{Y_e}" is true, and blocks with Y_e **output** only get smaller. But any block that consumes y ∈ Y_e **other than through X** (a pointwise/L² use of y, a projection Q/Π₂ estimated in L², Lemma 105-K's injectivity, any E_Ω/ζ bound using the class's sup structure) now receives f = ∇·G with G ∈ WL⁴ only — not in L², not pointwise. The doc admits the per-row check was not done. **Not PROVED: REDUCED**, pending a row-by-row list of every Y_e consumer in 105 §4 with "via X only: yes/no". |
| R5 | θ_𝒪 unfixed | s is ∝ θ_𝒪 and the θ-term dominates ×1300, so s is essentially θ_𝒪·(2/ν)F₂/M₀. Must be fixed in 105/12 before the value 1.25e-4 means anything; s ≤ 0.1 needs θ_𝒪 ≲ 800. |
| R6 | K* unchanged | Correct: slot is e-row only. |
| R7 | 105 lines 169–170 (B_w overlap) | Flag agreed; should be fixed by the owner of 105. |
Status: E_ee^tail flux slot **REDUCED** (not "Lemmas PROVED" as a package: 276.2(b) open, θ_𝒪 unfixed, constants IND, S1W).

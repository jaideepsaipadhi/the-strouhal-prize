# 88 — The lift return edge ℓ←g at |k| ≥ K_E (item A4, v22)

2026-09-28. Inputs: 78 §5.2–5.3 (g←ℓ = 1.03θ_g/θ_ℓ, loop condition L_ℓg < 0.97), 78 §6 (Lemma 78-3′), 66 §3.1 (Lemma 3′), §4.2 (lift), 79 §2 (C_hm = 108.7), 59, 72 (pairing), BASIS_SPEC §2.1 (at |k| ≥ K_E: ψ″(100), ψ₀(100) ∈ Ê; ℓ₀, ℓ₁ are LIFT).

| script | log | what | time |
|---|---|---|---|
| `scripts/lift_product_form.py` | `lift_product_form.log` | ‖Δℓ_j e^{imθ}‖ per unit trace at δ = 1/128 | <1 s |
| `scripts/lift_defect.py` | `lift_defect.log` (V = 0.25), `lift_defect_V05.log` (V = 0.5), `lift_defect_layer.log` (divergence-form variant) | flat-model Calderón defect D(k, m), sup over e₁-angle and v̄-direction | ~2 min each |

## 0. Summary
1. **In 78's product form, ℓ←g < 0.97 is unreachable** (§1). ℓ←g = ‖τ⁻¹·T[v](100)‖ measured in the ‖Δℓ‖ lift norm. A unit trace costs ‖Δℓ‖ = 6.6e2 (ψ′-trace) up to 1.5e7 (u_r-trace at m = 1), because the lift is narrow (δ = 1/128). An Ê direction has an O(1) T-row trace (≈ Λ_Rρ_R/W ≈ 1.3 per unit ‖v‖_g). So L_ℓg ~ 10³–10⁷. The 0.1 placeholder is wrong by ≥ 10³ as a product bound.
2. **The loop itself is (nearly) zero** (§2, Lemma 88-S). Take the flat model with frozen U = e₁. The Schur complement of the joint (Ê ⊕ ℒ_E) block against the T-row is **exactly the trace map τ**. Equivalently, L_ℓg L_gg⁻¹ L_gℓ = L_ℓℓ − τ, and the composite loop vanishes identically. The large product in item 1 is pure norm-splitting loss.
3. **Restructure (§3).** At |k| ≥ K_E, invert the (g, ℓ) block jointly, with the model Schur complement S_model := τ. The ℓ←g edge then leaves Z₀. It is replaced by a column-ℓ entry, the **Calderón defect D = ‖τ⁻¹(S − τ)‖**, which is driven only by v̄ = U − e₁ on the collar.
4. **D is computed in the flat model** with |v̄| ≤ V (worst angle and direction): **D ≤ 0.056 at V = 0.25 and 0.115 at V = 0.5.** It is linear in V (D ≈ 0.224V), maximal at k = K_E, and decays like k^{-½} (§4). The requirement < 0.97 holds with a margin ×17 (it would take V ≈ 4). **Status: REDUCED (IND).** The structure is PROVED in the model; the number is float and converged; the real-annulus corrections are estimated at ≤ 1e-2 relative.
5. **Cost moved elsewhere:** row g gets θ_g E·D/θ_ℓ, where E = ‖A_gg L_gℓ τ⁻¹‖ is the lift-extension constant. With 78's quintic lift, E ~ 10³–10⁷ in trace norm. **Recommendation: at |k| ≥ K_E (analytic sector, no Galerkin vector), replace the quintic ℓ₀, ℓ₁ by the Oseen-adapted lift ℓ(τ) := η·u^{e₁}_τ.** Then E ≈ 59 (IND) and row g ≈ 3.3θ_g/θ_ℓ, which replaces 78's 1.03θ_g/θ_ℓ.

## 1. What ℓ←g is, and why the product form fails [derivation PROVED; size IND]
At |k| ≥ K_E the lift rows are the velocity T-row: v_int|₁₀₀ − T[·]|₁₀₀ = 0 (18 l.75, 08 (T)), two per mode m ≠ 0 and one at m = 0 (BASIS_SPEC §3).
- For v ∈ Ê, v|₁₀₀ = 0, so L_ℓg v = −T[v](100).
- By Lemma 78-3′, T[v] = −𝔈_k∗(χR_g) ∓ 𝒮_k[ν∂_nv] on |x| ≥ 100 (single layer continuous, so the trace is well defined).
- 78's entry is ℓ←g = (θ_ℓ/θ_g)·sup_v ‖A_ℓℓ T[v](100)‖_ℓ/‖v‖_g, with ‖·‖_ℓ = θ_ℓω_ℓ‖Δℓ(τ)‖ and A_ℓℓ = τ⁻¹ (the lift diagonal is the trace map; T[ℓ] is the v̄-small part, §2).
- `lift_product_form.log` gives the per-unit-trace costs at δ = 1/128:

| lift function | ‖Δℓ_j e^{imθ}‖ per unit trace | at m = 1 | at m = 603 |
|---|---|---|---|
| ℓ₁ | per unit ψ′ = u_θ | 6.64e2 | 6.64e2 |
| ℓ₀ | per unit u_r (ψ = 100u_r/m) | 1.50e7 | 2.49e4 |

- The T-row trace of an Ê direction is O(1): for instance the collar-commutator part of v on [98, 99] reaches 100 through Λ_R ρ_R ≈ 190 in the W-weighted sup, i.e. ≈ 1.3 unweighted.
- Hence L_ℓg ≳ 6.6e2 in 78's norm, against a need of < 0.97. The norm is free (a SCALING choice), but no single lift norm makes both g←ℓ (per unit ‖Δℓ‖, 1.03) and ℓ←g small: the product g←ℓ·ℓ←g is norm-invariant, and it is ≥ ~10³ for the quintic lift. **Conclusion: close the loop by structure, not by a bound on the edge.**

## 2. Lemma 88-S (Schur complement = trace) [PROVED, flat model]
**Setting.** Half-plane y = 100 − r > 0 (interior), mode e^{iκx}, κ = m/100, frequency ω = kΩ. Frozen U ≡ e₁ (any angle to the normal), v̄ = 0. Operator Oseen_e₁ = iω + e₁·∇ − νΔ, with kernel 𝔈 on ℝ². T is 08's representation, built from the χ-sources only (χ = 1 on y < 1).

**Claim.** Let u_τ be the decaying interior solution (Oseen_e₁ u + ∇p = 0, div u = 0 on y > 0) with trace τ. Then T[u_τ] = 0 on y ≤ 0. Consequently:
- S = L_ℓℓ − L_ℓg L_gg⁻¹ L_gℓ = T-row(u_τ) = τ;
- T[ℓ] = 0, since supp ℓ ⊂ {χ = 1} and v̄ = 0 give no χ-sources;
- so L_ℓg L_gg⁻¹ L_gℓ ≡ 0.

**Proof.**
1. Let ũ = u·1_{y>0}. Distributionally, Oseen_e₁ũ + ∇p̃ = 𝓛, where 𝓛 is the layers carried by the Cauchy data of u at y = 0. Since ũ decays, ũ = 𝔈∗𝓛 (Liouville, as in 66 §3.1 step 2; for k ≠ 0 the symbol has no real zero).
2. Now let w = χũ. Then Oseen_e₁w + ∇(χp̃) = 𝓛 + c, where c is the commutator sources supported on 1 < y < 2. So w = 𝔈∗𝓛 + 𝔈∗c = ũ + T[u], and T[u] = (χ − 1)ũ, which is 0 on y ≤ 1.
3. Uniqueness of the Ê extension: u − ℓ ∈ Ê solves P L(u − ℓ) = −P Lℓ, and L_gg: Ê → H is bijective (78 F1). ∎

**Real geometry.** Green's identity on the circle is exact, so curvature is no obstruction. The only defect is U ≠ e₁ on the collar.
- Write u = ηu^{e₁}_τ + z, where u^{e₁}_τ is the Oseen_e₁ disk solution with trace τ (uniquely solvable for k ≠ 0 by the energy identity plus Fredholm), and η = 1 on [98, 100].
- Then T-row(u) − τ = −T[u](100) = 𝔈_k∗(f)|₁₀₀ + (the z-term through Lemma 78-3′), with f = ∇·(v̄⊗u + u⊗v̄) on the collar.
- **Every term is linear in v̄.**

## 3. Restructure [PROVED algebra]
On the (g, ℓ) block at |k| ≥ K_E, set A := the exact block inverse of [[L_gg, L_gℓ], [L_ℓg, L_ℓg L_gg⁻¹ L_gℓ + τ]]. In practice L_gg⁻¹ is replaced by 78's certified Ê inverse A_gg, and its defect is already booked in row g. Then

  I − A·L = −A·[[0, 0], [0, Δ]], with Δ := S − τ.

So Z₀ gains only a column-ℓ pair:
- **row ℓ: D := ‖τ⁻¹Δ‖**;
- **row g: (θ_g/θ_ℓ)·E·D**, with E := ‖A_gg L_gℓ τ⁻¹‖.

The block [[0, ED], [0, D]] has spectral value D. **The loop condition "L_ℓg < 0.97" is replaced by D < 1 − (row-ℓ slack)**, and 78's entries g←ℓ = 1.03θ_g/θ_ℓ and ℓ←g = θ_ℓL_ℓg/θ_g are deleted from Z₀.

Other entries:
- A_ℓg = −τ⁻¹L_ℓg A_gg enters ‖A‖. Its size is (θ_ℓ/θ_g)·L_ℓg, so large θ_ℓ/θ_g costs Z₂. Choose θ_ℓ ≈ 10θ_g (E ≈ 59 gives a row-g entry of 0.33).
- The rows c←ℓ and t←ℓ of 78 §5.2 are unchanged in form but are now multiplied by (I + A_ℓg-type) terms: they become d(κ_ct g_Tℓ^Y + κ_cgΓ̂_E)·E_{tr}/θ_ℓ in trace norm. **Re-evaluate them with E, not G_ℓ.**
- The trace norm on ℒ_E must be ℓ²/sup in k to match Ê's per-k structure (78 F3).

**Oseen-adapted lift (recommended).** At |k| ≥ K_E no Galerkin vector exists (BASIS_SPEC §2.1: K_gal < K_E), so the lift profiles are an analytic choice. With ℓ(τ) := ηu^{e₁}_τ:
- the datum is P L_kℓ = P[∇·(v̄⊗ℓ + ℓ⊗v̄) + η-commutators];
- ‖w PLℓ‖ ≲ w_K(2V‖∇u^{e₁}‖ + O(|τ|/kΩ));
- with ‖∇u^{e₁}‖ ≈ (|μ|/2)^{½}|τ|, |μ| = (kΩ/ν)^{½} = 62.9 at K_E, this gives E ≈ Γ̂_E d·w_K·2V·5.6 ≈ 59 (IND).
With the quintic lift, E = Γ̂_E d G_ℓ‖Δℓ‖/|τ| ≈ 8e2 to 1.8e7. **Adopt the Oseen-adapted lift at |k| ≥ K_E.** The quintic lift stays at |k| < K_E, where it lives inside T̂ (78 §5.2 last paragraph) and is not affected.

## 4. Computed D (`lift_defect.py`) [COMPUTED float, converged; IND as a real-geometry bound]
**Model.** u_τ is the half-plane Oseen_U solution (U = e₁ + v̄ const, |v̄| = V), ψ = Ae^{−κy} + Be^{λ₋y}. The source is f = (v̄·∇)u_τ·1_{y>0}; the divergence-form variant (`LAYER=1`) adds the single layer v̄_nτδ.
- D τ = [𝔈_{e₁}∗f](y = 0), computed in Fourier in η = sc·tan t with the midpoint rule. It agrees to 6 digits at N = 2000 / 8000 / 32000.
- D is the 2×2 operator 2-norm on (u_x, u_y) traces (m = 0: the u_x trace only), with the sup over 8 e₁-angles × 8 v̄-directions.
- Linearity check: D(V) = 0.00807 / 0.01607 / 0.03183 / 0.06246 at V = 1/16 … ½ (m = 1).

| k | m = 0 | 1 | 10 | 100 | 603 | 2000 | 6300 | 2e4 | 1e5 |
|---|---|---|---|---|---|---|---|---|---|
| 290 (V = 0.25) | 0.040 | **0.056** | 0.056 | 0.056 | 0.053 | 0.045 | 0.050 | 0.017 | 0.004 |
| 1000 | 0.019 | 0.028 | 0.028 | 0.027 | 0.027 | 0.024 | 0.021 | 0.017 | 0.004 |
| 1e4 | 0.006 | 0.008 | 0.008 | 0.008 | 0.008 | 0.008 | 0.007 | 0.006 | 0.004 |
| 290, divergence form | 0.040 | 0.048 | 0.047 | 0.047 | 0.045 | 0.040 | 0.050 | 0.017 | 0.004 |
| 290, V = 0.5 | 0.081 | **0.115** | 0.115 | 0.114 | 0.108 | 0.093 | 0.101 | 0.035 | 0.007 |

**sup D = 0.056 (V = 0.25).** The naive scale 2V/(ν|μ|) = 0.258 overestimates it by ×4.6.

**Real-annulus corrections (IND).**
- Variable v̄(θ, t): the defect is a sum of the constant-v̄ operators over v̄'s Fourier modes, so V → the Wiener norm V_W of U − e₁ on [98, 100].
- (u·∇)v̄: relative G_A/(V|μ|) ≈ 0.15/(0.25·63) = 0.01.
- Flat vs circle: ℓ_k/R ≈ 1e-4 and 1/(κR) for m ≥ 1 enter only the kernel geometry. Green's identity is exact, so these are O(1e-2) at m = 1.
- The η-commutators of the adapted lift sit on [97, 98], outside supp χ, so they do not reach D.
- Net: **D_real ≤ 0.224·V_W·(1 + 0.03) ≤ 0.06 at V_W = 0.25.**

## 5. Status

| item | status | evidence |
|---|---|---|
| ℓ←g definition (T-row of Ê, via 78-3′) | CLOSED (derivation) | §1 |
| ℓ←g < 0.97 in 78's product form | **OPEN → WITHDRAWN** (unreachable, ≥ 6.6e2) | §1, lift_product_form.log |
| Lemma 88-S (Schur = trace, loop ≡ 0, flat model) | CLOSED (proof) | §2 |
| Restructure: joint (Ê ⊕ ℒ_E) block, Z₀ entry D | CLOSED (algebra) | §3 |
| D < 0.97 | **REDUCED (IND)**: D = 0.056 (V = 0.25), 0.115 (V = 0.5), float-converged | §4, lift_defect*.log |
| Oseen-adapted lift at \|k\| ≥ K_E, E ≈ 59 | REDUCED (estimate) | §3 |
| c←ℓ, t←ℓ re-evaluated with E | OPEN (formula given) | §3 |

**Minimal missing inputs for CLOSED:**
1. A certified V_W = Wiener-sup of U − e₁ on 98 ≤ r ≤ 100 (all k, θ).
2. An arb version of `lift_defect.py`. It is cheap: the integrand is rational in η after exact exponential transforms, so arb quadrature or a closed-form residue sum works, plus a sup over (φ, direction, m, k) by boxes; monotone decay beyond m ~ 2e4 and k^{-½} must be proved or boxed.
3. A proof that the real-annulus corrections (§4 list) are ≤ 0.1·D.
4. E for the adapted lift, as a certified per-mode computation.

## 6. Self-referee
- **R1. Is 78's product form really dead, or just a bad norm?** The product g←ℓ·ℓ←g is norm-invariant per mode. With O(1) T-traces of generic Ê directions and E ≥ 8e2 for the quintic lift, it is dead. Only the composite vanishes. **Survives.**
- **R2. Lemma 88-S uses the decaying half-plane solution.** The real interior is bounded, but at |k| ≥ K_E the viscous part decays on ℓ_k ≈ 0.016. The potential part (e^{−κy}) at small m reaches the cylinder, and there u_τ differs from the disk solution u^{e₁}; that difference lives on r < 97, outside supp χ, so it does not enter T. **Survives, with the η decomposition of §2.**
- **R3. m-grid coarseness.** The sup is taken on 9 m values, and D is flat for m ≤ 603 (0.053–0.056). The 2000 → 6300 bump (0.045 → 0.050) should be densified before arb. It will not approach 0.97.
- **R4. Which T is the T-row: divergence or non-divergence F?** Both variants were computed; the max is unchanged (0.056).
- **R5. Z₂ cost of the restructure.** A_ℓg ∝ L_ℓg is large (~10³ in the quintic norm). With the adapted lift and a trace norm it is ≈ 1–2 per unit, but that is not computed. **FLAG for the next assembler run.**
- **R6. Everything numerical is float, with plug-in V.** The structure (§§2–3) is the deliverable. The number shows a ×17 margin.

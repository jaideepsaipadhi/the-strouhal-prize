# 354: the loop-Neumann lemma. PROVED as a theorem with four checkable hypotheses (H1–H4) plus one computable constant (Ξ). With the lemma, Z₁ = 0.085 (H1–H4 at the 221/320 values, P = 1) and stays ≤ 0.099 for any phase factor P ≤ 3 or for G up to 1.5. Budget 0.1327. All numbers IND. Overall status **REDUCED**.

Script: `ln354.py` (run from `scripts/`, < 1 s; reuses 352's `z1()` verbatim, including the s_w correction ×1.165 and the amplitude propagation 0.94 ≈ 0.106/0.1127) → `ln354.log`. No file outside a354 was edited.

## 0. What goes wrong without the lemma (recap of 352)
- O16 enters κ, ℓ₀S and the cross defect only through **Φ := L_A⁻¹P⊥B : X_S → (N0-readout)**.
- 346 sized Φ with c_N = 0.544. That number is the **chain** n0·D_w(S_R)/A₁², with n0 = 5.26 the worst-case Theorem-A gain per unit of D_w data.
- With Theorem A's certified inverse inserted honestly (N₃ loop 0.888, data-class conversions), τ_eff = 3.4–4.9 and Z₁ ≥ 0.22. **FAIL.**
- 352 named the cure: use a "direct" response, ×30–300 below the chain. But a direct march of the specific source S_R bounds Φ **only on the single vector h = x̄**. In κ, Φ acts on h = Σ⁻¹CL_A⁻¹h_A, which is not x̄. The lemma below bounds Φ on **every** h. Here A⁻¹ acts only on fixed functions built from x̄'s harmonics, and the coupling is handled by a Neumann/Gronwall factor.

## 1. Statement

**Setting.**
- τ = ln(x/R₀), similarity variable η.
- X := L²_w(ℝ_η) restricted to odd functions (Fix(S)), with Theorem A's hybrid weight w.
- L = ∂_ηη + (η/2)∂_η + 1 (OU), and L_A = ∂_τ − L − ε(τ)M with zero trace at τ = 0. The flux border is handled by P⊥ (254 §1.1).
- N0(φ) = sup_τ‖φ(τ)‖_w.
- B h := 2B(x̄′_ext, h) in similarity form (254 §2), and h ∈ X_S has the street norm sup_x W(x)|a_k(x)| (305).

**Hypotheses.**
- (H1) sup_{t≥0}‖e^{tL}‖_{X→X} ≤ C_sg.
- (H2) ε(τ)M = M₀(τ) + M₁(τ), with ‖M₀(τ)‖_{X→X} ≤ ε₀μ e^{−τ/2}. If M has an η-derivative part, it is M₁ with ‖e^{tL}M₁(τ)‖ ≤ ε₀μ₁ e^{−τ/2} t^{−½}.
- (H3) M, B and P⊥ preserve η-parity (Fix(S)), and ‖P⊥‖_{X→X} ≤ π⊥.
- (H4) The ring/time-shift symmetry: under t → t + c, x̄_k → e^{ikΩc}x̄_k, and the time-mean stress B(x̄, x̄) is invariant.

**Lemma LN (loop-Neumann).** Under (H1)–(H3) with M₁ = 0, for every source f with ∫‖f‖_w dτ < ∞,

  N0(L_A⁻¹P⊥f) ≤ G·∫₀^∞‖f(τ)‖_w dτ,  where G := π⊥C_sg·exp(2ε₀μC_sg).   (LN-1)

With M₁ ≠ 0, the same bound holds with G := π⊥C_sg·E_{½}(2ε₀(μ + √(2π)μ₁)C_sg), where E_{½} is the weakly-singular Gronwall (Henry) constant.

Consequently,

  ‖Φ‖_{X_S→N0} ≤ G·Ξ,  where Ξ := sup_{‖h‖_S≤1} ∫‖B h(τ)‖_w dτ,   (LN-2)

and Ξ is computed from **fixed functions of x̄ only** (§3).

**Corollary (loop).**
- κ ≤ (G Ξ/ Ξ₃₄₆)·κ₃₄₆ and ℓ₀S ≤ (G Ξ/ Ξ₃₄₆)·ℓ₀S,₃₄₆, i.e. **τ_eff = GΞ/Ξ₃₄₆**.
- Here Ξ₃₄₆ := n0·D_w-row, the quantity 346 used, which is equivalent to c_N 0.544. In the same per-unit-data class, τ_eff = G·N_win·P/n0 (§3).
- Nothing from Theorem A's worst-case gain n0 or from its N₃ loop 0.888 appears.

## 2. Proof

**(LN-1).** Let φ = L_A⁻¹P⊥f, so that φ_τ = Lφ + εMφ + P⊥f with φ(0) = 0. By parity (H3), φ(τ) ∈ X for all τ. Duhamel gives
  φ(τ) = ∫₀^τ e^{(τ−s)L}[P⊥f(s) + ε(s)Mφ(s)] ds.
Apply (H1) and (H2):
  ‖φ(τ)‖ ≤ π⊥C_sg F(τ) + C_sg ∫₀^τ ε₀μ e^{−s/2}‖φ(s)‖ ds,  with F(τ) := ∫₀^τ‖f‖ (non-decreasing).
Integral Gronwall then gives ‖φ(τ)‖ ≤ π⊥C_sg F(τ)·exp(C_sgε₀μ∫₀^∞e^{−s/2}ds) = π⊥C_sg e^{2ε₀μC_sg}F(∞). Take the sup over τ.

With M₁: the kernel gains a factor (τ−s)^{−½}. Henry's lemma applies because ∫e^{−s/2}(τ−s)^{−½} ds ≤ √(2π).

This is exactly the Neumann/Dyson series U = U_L + U_L εM U, summed: the n-th term is ≤ (2ε₀μC_sg)ⁿ/n!. The "perturbation bounded crudely" is the tail Σ_{n≥1}, of relative size G/(π⊥C_sg) − 1 = 5.7e-3 at the 221 values. ∎

**(LN-2).** Apply (LN-1) with f = Bh and take the sup over h. ∎

**Why this is not the 0.888 chain.** Theorem A's chain bounds L_A⁻¹ on **every** datum in the level-3 class, uniformly over windows. That is the sup-of-windows gain n0 together with the N₃ fixed-point loop. (LN-1) is a different inequality: an L¹_τ → L^∞_τ bound, exact for parabolic marching. It is sharp up to G for sources concentrated in one window. Both are valid; Z₁ may use the smaller. The O16 sources decay like e^{−γ₁R₀e^τ}, so they are of that concentrated kind.

**(H4) consequence: Lemma P (phase drop). PROVED.**
- Differentiate the invariance at c = 0: 2B(x̄, ikx̄) = 0 exactly. This uses the full nonlocal BS, because the time shift commutes with every x-operator.
- Write a street perturbation as h_k = (α_k(x) + ikβ(x))x̄_k + h_k^⊥, with α_k real.
- Then B(x̄, ikβx̄) = R_β, the commutator of β(x) with ∂_x and with Biot–Savart. It is linear in β′ only: ‖R_β(τ)‖_w ≤ |β′|·‖Q¹(τ)‖_w with Q¹ fixed.
- So the **common phase part of the loop perturbation drops out**. Only the amplitude multiplier α (which carries the same exact-phase η-cancellation as S_R mode by mode, since Re(α Q_k) = α Re Q_k) and β′ survive.
- In the loop, h solves the street ODE a′ = λa + g with g = (C·)_k. So β′ is controlled by |g|/|x̄_k|: the O17 forcing itself, not the street response.

## 3. Numbers (IND; `ln354.log`)
- G = 1.00567 (C_sg 1.000617 FD, ε₀ 0.155, μ = ‖M‖ = 1.625e-2 from 221, π⊥ = 1).
- Window factor N_win := ∫‖f‖dτ / D_w(f):
  - x̄ source (rate 2γ₁, x^{½}): 0.789, which matches 320's "≈ 0.7";
  - loop source (one x̄ factor, rate γ₁, W⁻¹, γ₁ = 3.962e-3, R₀ 300): **0.982**.
- P := the source-norm inflation of the loop perturbation over the exact-phase class used in 346. P = 1 for the α part (Lemma P); P > 1 only through β′ and h^⊥.

| case | τ_eff | Z₁ (Σ: K1 n480) | Z₁ (K3 n320) |
|---|---|---|---|
| coherent direct (h = x̄ only; 352 ratio) | 0.003 | 0.078 | 0.080 |
| **LN, P = 1, G 1.006** | **0.188** | **0.085** | **0.087** |
| LN, P = 2 | 0.376 | 0.092 | 0.094 |
| LN, P = 3 | 0.563 | 0.099 | 0.101 |
| LN, P = 1, G = 1.50 (if ε-coupling is e₀Λ̄_w = 0.204 per Theorem-A norm) | 0.280 | 0.089 | 0.090 |
| LN, P = 10 (full modulus/exact ratio; no Lemma P) | 1.878 | 0.154 FAIL | 0.157 FAIL |
| no Gronwall, crude 1/(1 − 0.888) | 1.667 | 0.145 FAIL | 0.148 FAIL |
| 346 status quo | 1.000 | 0.115 | 0.117 |
| rigorous chain (352) | 3.36 | 0.223 FAIL | 0.228 FAIL |

- Break-even τ_eff = 1.397, so admissible P·G ≤ **7.4**. Room is ×7 over the P = 1 case.
- In c_N language the lemma's effective constant is c_N^LN = 0.544·τ_eff ≈ **0.10** (P = 1). That is below the 0.146 model value and two orders below the honest chain.
- Variation over the NK ball: B(h, h) and w̃·∇ω̃ are quadratic. They sit in Z₂^J (254 §3), and (LN-2) bounds them too, with Ξ evaluated at radius r. So they cost G·Ξ·r, not the chain. No new Z₁ term.

## 4. Rigorous computations still needed (this is what "REDUCED" means)
1. **(H1) C_sg in arb.** This is the hybrid-weight OU semigroup bound on odd functions: a certified log-norm ≤ μ_L plus FD remainder, or a proof that the hybrid weight's tail (|η| > 6) keeps C_sg ≤ 1 + δ. For the pure Gaussian weight, C_sg = 1 exactly (self-adjoint, top odd eigenvalue 0).
2. **(H2) Theorem A's coupling ε(τ)M as an operator on L²_w(odd).**
   - This is the decisive check. 221's ‖M‖ = 1.625e-2 is in 221's normalisation; 320 §2 already flagged this.
   - 345's E_out/E_core rows (q·k′, sup q = 0.29 at η ≈ 7) indicate a derivative part M₁ and a tail growth that may not be bounded in plain L²_w.
   - Needed: μ, μ₁ certified, plus the decay ε(τ) ≤ ε₀e^{−τ/2}. Tolerance: G ≤ 7.4/N_win/P, i.e. 2ε₀μ_eff ≤ ln 7.5 ≈ 2.0 at P = 1. The room is large.
3. **(H3)** ‖P⊥‖ in the hybrid weight (≈ 1), and parity of the actual coupling rows (symbolic).
4. **Ξ in arb from the r280 orbit harmonics.** Ξ = ∫W⁻¹Σ_k[|α-row|·‖Re Q_k⁰(τ)‖_w + |β′-row|·‖Q_k¹(τ)‖_w + h^⊥-row] dτ. All Q are fixed functions of x̄ (ū_k, ∇ω̄_k, local-α BS), so this is arb quadrature with ETA-tail control (the 254/320 data-class caveat: profiles are non-Gaussian beyond |η| ≈ 6, so ETA sensitivity must be bracketed). It yields the true P; P ≤ 7 passes.
5. **β′ / h^⊥ rows from the joint solve.** Read sup|g_k/x̄_k| and the h^⊥ fraction from joint346's Σ⁻¹C columns. This is a float check, and IND-to-arb on the K_c 3 n_c ≥ 400 pod run already planned.
6. (Optional cross-check, not needed for Z₁.) The validated single solve w_R = L_A⁻¹P⊥S_R: numerical march, D_w-residual in arb, error ≤ chain × residual. This gives the explicit column and δD_R (254), and confirms the coherent row 0.003.

## 5. Honest status
- **PROVED:** Lemma LN (LN-1, LN-2) under H1–H3; Lemma P (phase drop) from H4, which is a true symmetry.
- **REDUCED:** the numerical inputs C_sg, (μ, μ₁, ε₀) in Theorem A's own coupling, π⊥ and Ξ/P. These are items 1–5 above, all finite, fixed-function computations. Item 2 is the one that could hurt, and it has ×7 room.
- **IND headline:** Z₁ = **0.085 (P = 1) … 0.099 (P = 3)** vs 0.1327 PASS. It FAILS only if Lemma P is dropped (P ≈ 10), or if the coupling is bounded no better than Theorem A's N₃ loop.
- **OPEN, carried over from 346/352:** interface inversion, K_c 3 at n_c ≥ 400, THD (345), Y_A recomputed with the joint inverse (p = 1).

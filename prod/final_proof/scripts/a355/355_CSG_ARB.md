# 355: C_sg and the coupling integral in arb. G ≤ 1.0987 and Z₁ = 0.086 (P = 1). H1 and H2 of Lemma LN are now CERTIFIED in Theorem A's r8c norm, using level-1 energy only.

Script: `csg355.py` (python-flint, prec 128). Run it from `scripts/` as `python3 a355/csg355.py 0.005 0.02` (264 s). Output goes to `csg355.{log,json}`. The gap input comes from `r8c_098_7.log`, which is `agrp_r8c.py 0.98 7` (Theorem A's weight as used in 341: λ₀ 0.98, R 7, c 1.73). No file outside a355 was edited.

## 0. Norm and what is not used
- X = odd functions in L²_ρ, with ρ = e^{2m}. On the core, m = η²/8 (|η| ≤ 7). On the tail, m′ = η/4 − √(η²/16 − c). This is r8c's equipotential tail, i.e. 341's ρ_w.
- Everything below uses only the level-1 identity ⟨k, Lk⟩_ρ = −Q_w(k). Q_w = ∫v′² + U v² in v = e^m k, with U = η²/16 − 3/4 on the core and λ₀ on the tail.
  - Integration by parts with ρ′ = 2m′ρ gives the antisymmetric part exactly. Its junction term s(7)ρ(7)k(7)² cancels against the one in ∫k′²ρ, as in 341.
  - No Q′ = −2X² (level-2) statement is used, so 299 does not apply.
- 320's FD value C_sg = 1.000617 was computed in a different weight (core 6, tail power 6.92). It is not the lemma's norm.

## 1. C_sg (H1). PROVED + arb
- ψ = ηe^{−η²/4} satisfies Lψ = 0 pointwise.
- The flux F(k) = ∫ηk = ⟨k, ℓ⟩_ρ, with ℓ = η/ρ, is conserved by e^{tL}.
- On ker F ∩ odd, r8c C1 gives the form gap Q_w ≥ 0.97985‖k‖². So e^{tL} is a contraction there (level 1: d/dt‖k‖² = −2Q_w).
- Π k := F(k)ψ/F(ψ), with F(ψ) = 4√π exactly. Define N² := ‖Πk‖² + ‖k − Πk‖².
- e^{tL} fixes Πk and contracts k − Πk, so it is an N-contraction.
- With ε := sin∠(ψ, ℓ) in L²_ρ, we have |⟨Πk, k⊥⟩| ≤ ε‖Πk‖‖k⊥‖. Hence (1 − ε)N² ≤ ‖k‖² ≤ (1 + ε)N².
- In arb: ‖ψ‖² = 7.08975787672, ‖ℓ‖² = 7.09035836640 (acb.integral; tails bounded analytically). This gives **ε ≤ 8.2743e-3**.
- Result: **C_sg ≤ √((1+ε)/(1−ε)) = 1.008309**. The bound is not sharp (FD in the other weight gave 1.0006), but it is rigorous.

## 2. ε₀‖M‖ (H2), replaced by a derivative-free N-log-norm. PROVED + arb
- Coupling: e₀P(x), with e₀ = R₀^{−½}, P k = c₀k + b₀k′, and x = e^{−τ}. These are 341's `coef()` (modes 4–12 and the h − G virtual-origin term).
- The b₀∂ part is **not** bounded on L²_ρ. 354's M₁/Henry route is avoided by integrating by parts inside the energy instead:
  - ⟨k⊥, b₀k⊥′⟩_ρ = −½∫(b₀′ + 2m′b₀)k⊥²ρ;
  - F(Pk) = ⟨k, φ₁⟩_ρ, with φ₁ = [ηc₀ − (ηb₀)′]/ρ.
- This gives d/dτ N ≤ e₀μ_N(x)N + N(f), with
  - μ_N = 2a + σ + r/2;
  - a = ‖ψ‖‖φ₁‖√(1+ε)/F(ψ);
  - σ = sup_η(c₀ − b₀′/2 − m′b₀)₊;
  - r = ‖Pψ‖/‖ψ‖.
- Gronwall then gives **G = π⊥·C_sg·exp(I)**, with I := e₀∫₀^∞ μ_N(e^{−τ}) dτ. This replaces 354's 2ε₀μC_sg. (LN-1) and (LN-2) carry over verbatim with N in place of ‖·‖.
- arb evaluation:
  - η-cells of 0.005 on [0, 25], aligned at 7. The tail beyond 25 is booked at 1e-30, as in 341.
  - τ-cells of 0.02 on [0, 12].
  - For x < e^{−12}: h − G = ξ₀x h″(t*) and the x-factors of b are explicit, so the contribution is ≤ e₀e^{−12} sup(μ_N/x) = 8e-8.
  - Coefficient enclosures were cross-checked against 341's `coef()`.
- μ_N(τ = 0) ≤ 5.08, and it decays like e^{−2τ} (modes x^{n/2}, n ≥ 4).
- **I ≤ 0.08583**. 354's value was 0.00504, so it is ×17 larger. 221's ‖M‖ normalisation undercounted it, as 354 §4 item 2 feared.
- Grid check: τ-cells 0.05 and η 0.01 give I ≤ 0.1652 and G ≤ 1.1895. Both are valid upper bounds; the finer one is quoted.

## 3. Recomputed (352 z1() and N_win 0.982 from 354, both IND float)
| | G | τ_eff | Z₁ K1 n480 | Z₁ K3 n320 |
|---|---|---|---|---|
| 354 (float C_sg, 221 ‖M‖) | 1.00567 | 0.188 | 0.085 | 0.087 |
| **355, P = 1** | **≤ 1.09867** | 0.205 | **0.0858** | 0.0876 |
| 355, P = 2 | | 0.410 | 0.0935 | 0.0953 |
| 355, P = 3 | | 0.615 | 0.1010 | 0.1029 |

The budget is 0.1327. The admissible phase factor is now P ≤ 7.4/G = **6.74** (it was 7.4).

## 4. Status
- **CERTIFIED (arb):**
  - C_sg ≤ 1.00831 in the r8c norm (level 1);
  - the r8c form gap 0.97985 at (0.98, 7);
  - I ≤ 0.0858;
  - G ≤ 1.0987 · π⊥.
- **Assumptions, flagged:**
  - (i) The lemma's ε(τ)M is exactly 341's e₀P(x(τ)) with x = e^{−τ}, and no extra e^{−τ/2} factor is assumed (one would only help). Other Theorem A terms, such as the ν∂ₓ² commutator (r8c 1.75e-2, which is not an OU term), are not included.
  - (ii) π⊥ = 1 (H3) is not certified here.
  - (iii) The modes are POD inputs, as in 341.
- **Still IND:** N_win, P (Ξ), and the z1() budget machinery. Z₁ = 0.086 holds at P = 1 and passes for all P ≤ 6.7.

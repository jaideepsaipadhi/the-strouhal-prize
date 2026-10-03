# 299 — Item 4: the outer-tail asymmetry in Q′ = 2⟨k_τ, −Lk⟩_w (265 R1)

Script: `scripts/a299/qtail299.py` (python-flint arb, prec 128, < 1 s), log `qtail299.log`.
Edited: nothing else. 297, 265, 293 and agrp_unified.py are untouched.

**Verdict: OPEN, and it is structural.** No bound of the form "commutator ≤ ε_Q·Q" or "≤ ε·X²" with ε < 1 exists. The asymmetry is not a perturbation of 265 R1. It removes the X-dissipation completely for functions that live in the tail. The R₀ = 300 loop and the 291 budget were **not rerun**, because no valid ε_Q exists to feed into them. A sensitivity run would have no meaning.

## 1. Exact form of the commutator
Work on η > R = 7 with the r8c weight w = e^{2m}, m′ = η/4 − s, s = √(η²/16 − c), c = λ₀ + ¾. Put v = e^m k.
- e^m L e^{−m} v = v″ + 2sv′ + (s′ − λ₀)v = −Hv + Dv, where
  - H = −∂² + λ₀ (this is r8c's U on the tail, so it is symmetric);
  - D = 2s∂ + s′ = s∂ + ∂s (antisymmetric, with a coefficient s ~ η/4 that is **unbounded**).
- Q = −⟨Lk, k⟩_w = ∫v′² + Uv². This form has no point terms: the kink terms from the jump of m′ at R cancel. So Q only sees H, and r8c's gap g is valid for Q.
- The two derivatives:
  - true: Q′ = 2𝔮(v_τ, v);
  - chain (265 R1): 2⟨k_τ, −Lk⟩_w.
  - They differ by C = 2⟨v_τ, D_Q v⟩, with D_Q = D plus a point term s(R)v(R)δ_R.
  - The point term can be removed with the corrected energy Q̂ = Q − s(R)Σ_± v(±R)². The D-part cannot be removed.
- Unperturbed flow (κ = 1, N = 0), with X = ‖Lk‖_w and Y = ‖Hv‖:
  - Q′ = −2Y² + 2⟨Dv, Hv⟩;
  - C = 2‖Dv‖² − 2⟨Hv, Dv⟩;
  - X² = Y² + ‖Dv‖² − 2⟨Hv, Dv⟩.
- At low frequency in the tail, ‖Dv‖ ≈ 2‖sv′‖ dominates. Then C/X² → 2, i.e. Q′ ≈ 0·X², where the chain assumes −2X².

## 2. Arb witnesses (admissible test functions)
Each test function is k = e^{−m}v with v = b(η₀) − α·b(η₁), where b = (1 − t²)⁴ is a bump on |η − η_i| ≤ ℓ. The constant α makes the flux functional ∫ηe^{−m}v vanish. Each k is odd-extended, smooth, and supported in the tail.

| η₀, η₁, ℓ | C/X² | C/Q | Q′/X² (chain asserts −2) | Q′/Q |
|---|---|---|---|---|
| 12, 24, 3 | 1.93184 | 95.14 | −0.0682 | −3.36 |
| 20, 40, 4 | 1.97196 | 181.7 | −0.0280 | −2.58 |
| 40, 80, 8 | 1.98177 | 223.9 | −0.0182 | −2.06 |
| 60, 120, 6 | 1.99491 | 849.1 | −0.0051 | −2.17 |
| 100, 200, 10 | 1.99563 | 921.6 | −0.0044 | −2.02 |

- **C/Q is unbounded**, so no ε_Q·Q bound and no additive Grönwall term exists.
- **C/X² → 2**, so no ε·X² bound with ε < 1 exists, and **g → g(1 − ε_Q) is impossible**.
- The level-2 inequality dQ ≤ −2(1−a)X² + 2XS, which is r8c's and the input to 265 §3 and agrp_unified, **is false** in the r8c weight.

## 3. What survives, and what breaks
- **Survives: decay of Q.** Q′ = −2Y² + 2⟨Dv, Hv⟩, and ⟨Dv, Hv⟩ = ½⟨[H, D]v, v⟩ + (boundary terms at R) ≈ 2∫s′v′², which is lower order. In the witnesses Q′/Q ≤ −2.0, comfortably above g ≈ 0.97. So an energy argument run in (Q̂, Y) gives Γ₁-type decay. The relative a-terms that are zero or first order (F₀, F₁, B₀c_d, d₂, the Z/g piece of a_g) are controlled by Y, after recomputing c_d and C_L relative to Y. This still has to be derived; it is not done here.
- **Breaks: every X-readout.** LkJ (the window L² of ‖L_ck‖), m₂ = c_τLkJ + 1/q_e, the ∂_τ readout ‖k_τ‖ ≤ c_τ‖L_ck‖ + …, and any a-term measured relative to X. The reason: X ≤ Y + ‖Dv‖, and ‖Dv‖ ~ ‖ηv′‖ is **not** controlled by Y or Q (in the witnesses X²/Q ≈ 50–460).
- 297's ε = 0.0196 (Lemma F₂) remains valid. There one argument of the pairing is the explicit G′ with Gaussian decay. Q′ has the unknown k in both arguments, so no comparable smallness is available.

## 4. Routes forward (none done here)
1. **Weighted tail estimate.** A separate energy for ‖sv′‖_tail, for example d/dτ of ∫s²v′² on the tail, to control X by (Y, data). This is new and nontrivial, because the coefficient s grows like η.
2. **Symmetrise the weight.** Use the Gaussian weight on all of ℝ, where L is exactly w-symmetric and 265 R1 holds. The cost is the r8c tail gains: r8c's constants g, T^w, C_L, etc. would have to be re-certified in the Gaussian weight.
3. **Work in (Q̂, Y) throughout** and replace the m₂/∂_τ readout with a level-3 energy for k_τ.

## Status
| item | status |
|---|---|
| 4 — Q′ tail asymmetry (265 R1) | **OPEN (structural).** The commutator is O(1)·X² (C/X² → 2, arb witnesses) and C/Q is unbounded. No ε_Q exists. The R₀ = 300 loop and 291 budget (b0_A 19.515, Z2 1656.93, ln B < 64.0754, threshold 0.6430) from 297 are **conditional on 265 R1, which is now known to be false in the r8c weight**. |

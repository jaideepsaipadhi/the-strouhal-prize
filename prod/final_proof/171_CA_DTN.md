# 171 — c_A under the DtN edge (item 10, v29)

Script: scripts/cAe.py → cAe.log (sympy exact for |m| ≥ 3; mpmath minimising sequences for |m| = 1, 2; < 5 s).

## Setting
- 108 (v) and 85 step 5 (the A-bootstrap) use ‖Δv‖ ≤ c_A‖Av‖. 121 gives c_A = 5.26 for Dirichlet D₂ at R₂ = 100; this is the m = 1 value, computed in the class ω(R) = 0.
- Under the DtN edge the natural frame is 138's (H-DtN): v extends to Ω_e = {r > 1}, the Leray projector is P_e, and Δv = −A_e v + ∇π with π harmonic and decaying on Ω_e, ∂_rπ = (Δv)_r at r = 1.
- On a bounded D₂ with a FREE (natural) trace at R₂ there is no usable c_A. If ω is harmonic and m ≠ 0 (so the harmonic conjugate is single-valued), then Δu = ∇^⊥ω is a pure gradient, so PΔu = 0 while Δu ≠ 0: c_A = ∞. This does NOT cover 170's (E′), which is a genuine BC on D₂; its c_A is a separate question (below).

## Result (frame: Stokes/P_e class on Ω_e, 138's H-DtN) [PROVED]
Per mode, ψ = g(r)e^{imθ} with ω = g e^{imθ}. The constraint class comes from ψ = ψ_r = 0 at r = 1 and decay at ∞: Green orthogonality of ω holds only against the decaying harmonic r^{−m}, i.e. ∫₁^∞ g r^{1−m} dr = 0. The growing harmonic r^{m} gives no constraint, because its flux at infinity does not vanish.
- The pressure is π = c r^{−m} with |c| = |g(1)|, so ‖∇π‖² = m|g(1)|².
- Hence γ_m² = m / min{E(g) : g(1) = 1, ∫g r^{1−m} = 0}, where E(g) = ∫(g′² + m²g²/r²) r dr.
- c_A,m = (1 − γ_m²)^{−½}.
- **|m| ≥ 3.** The Euler–Lagrange minimiser is g = a r^{−m} + b r^{2−m}, both terms of finite energy, giving
  γ² = 3/5, 1/2, 5/11, 3/7 at m = 3, 4, 5, 6, and γ² → 1/3 as m → ∞. So **c_A^e = 1.581 (m = 3), decreasing to 1.225.**
  Consistency: the large-m value matches 72's "≤ ×1.23 for m > 263" for Dirichlet.
- **|m| = 1, 2: γ = 1, c_A^e = ∞ [PROVED NEGATIVE, as a sup over the Stokes/P_e class on Ω_e]. The minimisers live at r ≫ R₂, outside anything the core inverse actually produces.** The unconstrained minimiser r^{−m} has E = m, which equals the pressure energy. The moment constraint can be met by a tail far out at vanishing cost:
  - m = 1: a tail c ≈ log L/L² on [2L, L²] meets the constraint at cost O((log L)³/L⁴); truncating r^{−1} at L costs O(L^{−2}). Total E − 1 = O(L^{−2}).
  - m = 2: a constant tail c on [L, L²] with c·log L = M ≈ ½ costs 4c² log L = 4M²/log L → 0; truncation costs O(L^{−4}).
  These analytic bounds are the proof. The sequences in cAe.log are numerical confirmation.
  
  The explicit sequences in cAe.log give γ² ≥ 0.99991 (m = 1, L = 1e2) and γ² → 1 as 1 − O(1/log L) (m = 2: 0.892, 0.946, 0.973 at L = 1e2, 1e4, 1e8).
  This is the 2-D exterior Stokes paradox in H² form. It is the R₂ → ∞ limit of 121's Dirichlet growth: m = 1 goes as R/ln R (222 at 1e4), and m = 2 grows logarithmically (2.69 → 4.05).

## Consequences
1. **108 (v) does not transfer in the H-DtN/Ω_e frame.** The c_A of the bounded D₂-problem with 170's (E′) is a different quantity and stays OPEN (not negative). The A-bootstrap is valid for |m| ≥ 3, where c_A^e ≤ 1.581, better than Dirichlet's 5.26. It fails for |m| = 1, 2.
2. **138's Π_S** (linear in √c_A, "sharp at |m| = 1") inherits the same gap: its DtN-edge use of c_A = 5.26 is unsupported at |m| = 1, 2. This is 138 S2, now answered negatively.
3. **Fix (REDUCED, OPEN).** The minimising sequences live at r ≫ R₂, where the true field is an exterior Oseen solution at frequency |k| ≥ K_E. That solution is exponentially damped in the far field (Im μ_k > 0, κ_k ≈ k²Ω²ν for small kΩ, larger for |k| ≥ K_E), so the escape to infinity is not in the H-DtN class.
   - Conjecture (OPEN, untested): restricting to the class {v on r > R₂ an exterior Oseen(e₁, k) solution} gives c_A,m comparable to Dirichlet c_A at an effective radius R₂ + O(ℓ_k), with ℓ_k = 1/κ_k.
   - That needs a lemma bounding ∫_{R₂}^∞ g r^{1−m} dr and the far energy by the trace at R₂ through Λ_k: 1-D, explicit Bessel functions (K_m(μ_k r)e^{λx} expansions). OPEN, moderate cost.
   - Fallback: keep Dirichlet at R₂ for |k| ≥ K_E (108 §2.2's per-harmonic BC), which has c_A = 5.26. Theorem 1 does not need the DtN there. The DtN was wanted only for Y₀^blend at |k| < K_E.

## Status
| item | status |
|---|---|
| c_A^e for \|m\| ≥ 3 under H-DtN | **PROVED** (exact): 1.581, decreasing to 1.225 |
| \|m\| = 1, 2 | **PROVED NEGATIVE**: γ = 1, c_A^e = ∞ in the Stokes/P_e class |
| c_A in the Oseen-restricted class | OPEN (conjecture; 1-D Bessel lemma) |
| c_A of the D₂-problem with (E′) (170 A3) | OPEN (not addressed by the Ω_e result) |
| Recommended now | Dirichlet at R₂ for \|k\| ≥ K_E (c_A = 5.26), DtN for \|k\| < K_E, per 108 §2.2. **This suspends 170's (E′) route for \|k\| ≥ K_E** until either (E′)'s c_A or the Oseen-class lemma closes. 170 Thm 170-2 remains true, but it is not currently used. |

## Referee (2026-09-29)
Maths ACCEPT: the variational class and normalisation, and the exact m = 3 check (a = 2, b = −1, E = 5).
AMENDs, all applied: the m = 1 rate is O(L^{−2}); the analytic bounds for m = 1, 2 are added; the bounded-domain remark is scoped; the negative result is scoped to the H-DtN/Ω_e frame; the (E′)-D₂ c_A is OPEN; the Oseen-class claim is marked as a conjecture; 170 is synced.

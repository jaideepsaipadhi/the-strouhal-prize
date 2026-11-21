# 468 — The Woodbury remainder: the counts do NOT give |R| < 1 over a period; multi-shooting fixes it

## The gap (in 456, Lemma 1.3 step (b))

The counts (464–466) give coercivity of the comparison form on Q = E^⊥:
a_t(q) ≥ δ|q|² with δ = 0.05 (near) and 0.01 (mid).

That yields Q-decay only while the solution **stays** in Q. It does not.
- Data q₀ ∈ Q excites P through PLQ. P then grows (multipliers ≈ 1, ‖M‖ ≈ 6.5) and feeds back through QLP.
- The coupling is not small: c ≈ s̄ + |U|ξ_P = O(1–10).
- So R = (I−Π)M(I−Π) over one period has no reason to be < 1. A single-period small-gain bound costs about c²T/δ ≈ 10³.

Fixes that do not work:
- **Cones / exponential dichotomy.** These need a gap ≳ 2√(c_PQ c_QP). Since c grows like |U|ξ_P, the requirement runs away until νξ > 2|U|, i.e. ξ ≈ 75. That means N ≈ 10⁵–10⁶, which is the space-time size we escaped. Dead.
- **Moving frame P(t) = Φ(t,0)E.** It makes the system block-triangular. But coercivity on P(t)^⊥ is then a new, uncomputed condition, and the frame moves. Not closed.

## The fix: short steps, plus the Neumann series computed rather than bounded

**Short step τ.** Take q₀ ∈ Q and v = Φ(t)q₀. The energy identity gives d/dt ½|v|² = −a_t(v) ≤ −δ|Qv|² + C|Pv|². Since |Pv(t)| ≤ c_PQ t|q₀|,

‖Q Φ_τ Q‖ ≤ 1 − δτ + O((c² + C)τ²) < 1 for τ < τ* ≈ δ/(c² + C).

Here c_PQ = ‖L*P‖ is finite because P is smooth. **So a per-step contraction holds** [P modulo constants].

**Woodbury with computed iterates.** Note that R^k over whole periods is not a product of the per-step contractions, because the projections sit only at the ends of each period. So use the cyclic multi-shooting form:
- I − Shift∘diag(Φ_j) on (L²)^S, with S = T/τ;
- per-step split Φ_j = F_j + R_j, with ‖R_j‖ ≤ 1 − δτ + O(τ²);
- the F_j built from n forward plus n adjoint τ-integrations per step. Summed over a period, that is still n period-integrations each way.

Below, "M = F + R" means this cyclic operator. Over a full period M = F + R, where F = MΠ + ΠM(I−Π) is built from forward columns Me_i and adjoint rows M*e_i.

The Schur complement needs (I−R)^{-1} applied to the finitely many known functions in ran F. Write (I−R)^{-1}g = Σ_{k<K} R^k g + tail.
- Each R^k g is one more validated integration of a **specific** function, not an operator bound.
- The tail is bounded through the per-step contraction: the k-period norm is at most e^{−δ·kT}·(prefactor ∼ c²/δ²).

So the certificate costs about

n · K one-period integrations, with K ≈ (1/(δT)) · ln(prefactor/target) ≈ 15–20 periods at δ = 0.05.

That is about 200 · 17 ≈ **3–4·10³ period-integrations**. This is roughly 17× the column count. It is still tractable, it is embarrassingly parallel, and it is far below the space-time core.

## Consequences for the integrator

1. It must handle **both** the forward and the adjoint linearisation, since rows come from the adjoint.
2. It must run for many periods per column, using the same orbit coefficients and periodic in t.
3. Every column needs a rigorous defect bound in the zone-weighted norm of 456 §6, because the per-step contraction lives in that norm.
4. A larger δ (a bigger E) cuts K linearly. So the size of E becomes a cost trade-off, not a hard requirement:
   - E = 127 + 36 at δ = 0.05/0.01, or
   - roughly 2× E at δ ≈ 0.3, which divides K by about 6.

Status: the per-step bound is [C]. It needs explicit C and c_PQ from the 465 envelopes. The tail-prefactor bookkeeping is [O]. This supersedes 456 Lemma 1.3(b) "prove |R| ≤ ρ < 1" as stated.

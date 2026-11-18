# Referee report on 382 (harmonic slaving), 2026-11-18

**Verdict: AMEND.** The construction is valid, and its central point stands: the NK proof accepts any x̄, so how x̄ is
computed changes no proof constant. But Lemma 1 is misstated in two places, Lemma 2's recurrence is incomplete,
the convergence numbers are optimistic by a wide margin, and the budget table overclaims, because
certification is untouched.

## Findings

**R1 (Lemma 1, misstatement, minor).** "M = k occurs … with indices (2k, −k)" is false: that pair has M = 2k and is
already a (↓) term. M = k occurs only with the other index 0. Fix the sentence.

**R2 (Lemma 1, real error).** "The only coupling to higher harmonics is linear, through the *given* functions
u_{−m}" holds only for m ≤ K_c. For m > K_c the coefficient u_{−m} is itself a tail unknown, so the (↓) term
N_{−m}u_{k+m} is bilinear in the tail. The forward-substitution structure survives (the term is lagged), but the
linearisation must also differentiate the coefficient.

**R3 (Lemma 2, recurrence incomplete).** The error bound keeps only Σβ_m|e_{k−m}| + Σβ_m|e_{k+m}|. The full
linearised recurrence is |e_k| ≤ Σ_{l≠k} β_{k−l}|e_l| over **all** indices l, including negative tail indices
(|e_{−p}| = |e_p|), with β_{k−l} built from tail coefficients when |k−l| > K_c. With E = max θ^{−|k|}|e_k|
the correct sufficient condition is

  sup_k Σ_{l new} β_{k−l} θ^{|l|−k} < 1,   ρ = sup_k Σ_{l old} β_{k−l}θ^{|l|−k} / (1 − sup_k Σ_{l new} β_{k−l}θ^{|l|−k}).

The extra terms (l = −p with p > K_c) carry β_{k+p} ~ |u_{k+p}|, which is small. So 382's formula is the leading
part, not the bound. The amended lemma must use the full sum, or a stated tail majorant for it.

**R4 (numbers, significant).** With 382's own model β = (0.363, 0.044, 0.032), the optimum is ρ ≈ **0.77** at θ ≈ 0.92,
not "≈ 0.6". 382 never evaluated the formula with m = 2, 3. That is ≈ 54 plain sweeps for 10⁻⁶.

**R5 (GMRES claim, wrong).** "GMRES needs 8–12 iterations because the spectrum is in a disc of radius ρ": for a disc
centred at 1 with radius ρ, the GMRES worst-case rate is exactly ρ per iteration, so there is no acceleration. Expect ≈ 25–55
iterations unless the spectrum clusters (it may, since this is a non-normal chain, but that is unshown). Each iteration is still
cheap (stored-LU triangular solves). Fix the claim.

**R6 (per-k radii, unsupported).** v99's radii are decay distances from a *fixed source* in a uniform stream. The
source for harmonic k is P_k^↑, which extends as far as the lower harmonics do (products u_a u_{k−a}, for example u₄u₅ for
k = 9), not from r = 1. v99 itself only concluded "k ≥ 9: no outer zone, r ≤ 62". So the radii 41/24/15/9 and the
"8–12 GB" figure are not supported. A cut that is too small is caught by the exact residual (no unsound certificate), but the
memory claim must be downgraded to "r ≤ 62 for all tail k (v99); tighter per-k radii need the forcing extent of
P_k^↑ measured on the orbit".

**R7 (budget, overclaim, significant).** The table compares *orbit* memory only. The certified core inverse
(certinv / C of 105, 57 §3) must still invert the **coupled** DF(x̄) over the harmonic band of x̄. That step is
not touched by 382 and has the same per-k block memory. Peak pipeline memory = max(orbit, certification), so
382 does **not** lower the binding peak unless certification is restructured too. (Using the triangular
solve as the approximate inverse A is not viable: Z₀ would contain the dropped downward coupling ~ρ ≈ 0.77 ≫ the 0.34
budget.) State this in §6.

**R8 (outer loop, missing term).** The core Newton carries Ω as an unknown, and L̂_k depends on Ω. The outer loop must
include ∂t_k/∂Ω ≈ L̂_k⁻¹(ik δΩ t_k) (size ≈ δΩ|t_k|/Ω, small). Mention it. The k = 1 gain estimate (§5) mixes
normalisations (‖core⁻¹‖ in X units against β in resolvent units). It is an order-of-magnitude estimate, labelled IND, and that is acceptable.

## What survives
- Lemma 1 (with R1/R2 fixes) is an exact, useful identity.
- "Proof constants unchanged" holds for Y and Z, which are evaluated on the final x̄.
- 382 is a modest memory lever for the **orbit** stage only. Its value depends on whether the orbit stage or the certification stage is
  the binding memory peak. This was not established; settle it before investing in 382.
- Recommendation: amend 382 as above. 383 (a high-k discount in the Y-norm) remains the lever that could cut K_s
  itself, and therefore both stages.

## Addendum: which stage binds (R7, settled from the ledger)
Ledger v16/56: certinv2 costs 24 GB and 2.7–4.5 h **per harmonic** at n = 3.75e5, with cost ∝ n²·b. At K_s ≈ 20–22 the certification
stage (≈ 60–100 h) dominates the orbit stage in time, and is comparable in memory. **382 does not touch the binding
stage.** Its practical value is to make the orbit easier to produce; the overall compute does not fall. The real reduction has to
come from making K_s smaller (383: high-k discount in Y), or from making certification per-harmonic cheaper.

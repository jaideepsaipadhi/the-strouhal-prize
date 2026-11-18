# 388 — Buffer-Schur closure: certify only k < k_c ≈ k₀ + O(10); the street coupling across the cut is paid by a float buffer

Status: 2026-11-18. Refereed (387_388_REFEREE.md): lemma ACCEPT; band reduction REJECTED as stated (R388-1: ε_E decay unproved; Combes–Thomas gives ≈ 0.95/harmonic). CONDITIONAL on measured ε_E(w). Also R388-3 (NK budget with A = L⁻¹), R388-4 (interface).

## 0. Where the band end really comes from
Lemma T′ (387) inverts the **full** tail block Q L Q (all |k| ≥ k₀, with the full time-dependent U, street included) once
k₀ ≈ 40. So the street is not what blocks invertibility of the tail. What forces a wide certified band (≈ 120 in 105) is the **cross
coupling across the cut**: the street harmonics ū_j (|j| ≤ K_s) couple the core harmonics just below k_c to tail harmonics just above it, and a
crude Schur bound ‖S_c⁻¹‖·‖PLQ‖·‖(QLQ)⁻¹‖·‖QLP‖ ≫ 1. The fix is to compute that cross term (its near-cut part is finite) and bound only the error.

## 1. Lemma 388 (buffer Schur)
Let P = projection onto |k| < k_c, Q = I − P, with k_c ≥ k₀ (387) so that T := (QLQ)⁻¹ exists with ‖T‖_{L²→H¹} ≤ τ (387; the H¹
part comes from step 1 of the proof). Let B be **any** bounded operator from Q-data into the buffer band Q_b = {k_c ≤ |k| < k_c + w}
(in practice a float Galerkin inverse of the buffer block). Put

  S_B := PLP − PLQ·B·QLP  (an operator on the core: finite in k, explicit),
  E := I_Q − QLQ·B,  ε_E := ‖E·QLP‖,  ℓ := ‖PLQ‖.

If S_B is invertible with ‖S_B⁻¹‖ ≤ s and **s·ℓ·τ·ε_E < 1**, then L is invertible, and

  L⁻¹ = [ S⁻¹, −S⁻¹ PLQ T ; −T QLP S⁻¹, T + T QLP S⁻¹ PLQ T ],  ‖S⁻¹‖ ≤ s/(1 − sℓτε_E).

**Proof.** The exact Schur complement is S = PLP − PLQ·T·QLP. Since QLQ·T = I_Q, T − B = T(I_Q − QLQ·B) = T·E, so
S − S_B = −PLQ·T·E·QLP and ‖S − S_B‖ ≤ ℓτε_E. A Neumann series gives S. Then apply the standard 2×2 block inverse. ∎

**Everything in the smallness condition is finite and computable:**
- PLQ only sees tail harmonics k_c ≤ |k| < k_c + K_s (coupling width K_s). So ℓ is a finite block norm.
- B·QLP lands in the buffer. QLQ·B maps the buffer to |k| < k_c + w + K_s. So E·QLP is a finite-band operator: its residual
  (I − QLQ·B)·QLP is computed exactly in k, with spatial enclosures as for any certified residual.
- τ comes from 387 (closed form in the certified sups).
- Only S_B needs a **certified** inverse, and it lives on |k| < k_c. **The buffer is float only.**

## 2. Size of the buffer (IND)
ε_E is the part of the core→tail response that the buffer does not capture: tail harmonics beyond k_c + w excited from the cut.
The response decays from the cut at the street ratio q per harmonic (q ≈ 0.12 at Re 50, ≈ 0.43 at Re 65; same mechanism as x̄'s
harmonic decay, IND), so ε_E ≈ ‖QLP‖·q^w.

τ from Lemma T′ at Re 50 (T* = 15.4, Ω = 0.3825, C_U = 1.5, ν = 0.04): β = k_cΩ − T*, factor ((c+√(c²+4))/2)² with c = C_U/√(νβ):

| k_c | 45 | 50 | 55 | 60 |
|---|---|---|---|---|
| β | 1.81 | 3.72 | 5.64 | 7.55 |
| τ (L² part) | 18.2 | 4.6 | 2.1 | 1.2 |

With s ≈ 70 (amplitude mode, 386 §0) and ℓ ≈ 10 (|ū₁| scale, IND), k_c = 55 needs ε_E ≲ 7e-4. That is w ≈ 4 buffer harmonics at q = 0.12,
or w ≈ 9 at q = 0.43.

**Result (IND): certified harmonics k < 55 plus ≈ 4–9 float buffer harmonics**, against ≈ 66 certified (Re 50, 387 alone) or ≈ 120
(Re 65, 105). The same lemma applies at Re 65 (k₀ ≈ 41 from 387, so k_c ≈ 60 and w ≈ 9): **Re 65's band also drops from 120 to ≈ 60.**

## 3. What has to change in the architecture (the price)
1. **Norms.** Lemma T′ is an L²/H¹ (energy) statement. The tail must be carried in energy norms for k ≠ 0. That is natural for k ≠ 0:
   the harmonics decay exponentially downstream (ASM §8.4), so the weighted-sup machinery is only essential at k = 0 (group A). Proposed
   X = [k = 0: existing sup/group-A norm] ⊕ [0 < |k| < k_c: certified core, as now] ⊕ [|k| ≥ k_c: H¹ energy].
2. **Interfaces.** PLQ feeds the core rows (including k = 0, via the Reynolds stress Σ_j ū_j ⊗ u_{−j}, where u is tail) with L²-type data.
   The core inverse needs an L²-data → core-norm bound. That is local L² → H² → sup (Agmon) on the bounded core D₂ (105 already
   has local L² slots, 179/182). For k = 0 the tail-generated Reynolds stress is ū_j ⊗ u_{−j} with |j| ≥ k_c − K_s, so it involves only
   tiny street harmonics. **Open but expected small** (|ū_{k_c−K_s}| ≲ q^{k_c−K_s}).
3. **Conversion (04 note).** It is no longer needed on the tail (the tail stays in L²/H¹). It is needed only for the data maps above.
4. 382's harmonic slaving becomes the natural way to compute B (one block at a time, float).

## 4. Bottom line
Certification cost scales with the certified band: 120 → ≈ 60 at Re 65; 66 → ≈ 55 at Re 50 (the gain is smaller there, because Re 50
was already near the T′ floor). Together with 386: Re 50, **≈ 55 certified harmonics with b ≈ 2K_s ≈ 20**, against the Re 65 plan of
120 harmonics with b ≈ 40. That is ≈ 4–8× less certification (IND).

## 5. Self-referee
- Lemma 388: pure algebra (Schur plus Neumann). Correct as stated, given T exists and is bounded (387). ✓ The identity T − B = T·E needs
  QLQ·T = I_Q, which holds by definition. ✓ No assumption that B is close to T beyond ε_E. ✓
- Norm consistency: ℓ, τ and ε_E must be measured in the same pair of spaces (H¹ tail, core-data norm). §3.2 flags the core-side
  conversion as OPEN. The lemma itself is norm-agnostic.
- §2: q-decay of the response is IND (the operator Green's function in k, not x̄'s harmonics). The first float run of B would measure it directly
  (‖E·QLP‖ against w). s ≈ 70 and ℓ ≈ 10 are rough. The conclusion k_c ≈ k₀ + 10–15 tolerates a ×10 error in sℓ (one or two more
  buffer harmonics).
- The τ table uses 387's model T* (IND).
- Verdict: **ACCEPT (lemma PROVED; band reduction IND; one OPEN interface: L²-data into the core and the k = 0 rows).**

# ASM_NORM2_H3 — corrected H3 for ASM_NORM §5 (item asm-norm-h3-fix, prefix asm_norm2_)
Pure math. No runs. Replaces the H3 bullet of ASM_NORM §5 (the referee note at ASSEMBLY_LOG line 364 applies).

## 1. What fixRe imposes
spec_core.py:181 'fixRe' rows are [drag, Re−Re_target, Im amp], with Re an unknown and the Re row trivial. This is equivalent to F = (F_U, g_D − D, p) with
  p(U) = Im⟨φ, ω̂₁⟩,  ⟨φ, f⟩ := Σ_j conj(φ_j) f(z_j)  (vdot convention).
Only Im⟨φ, ω̂₁⟩ = 0 is imposed. **Re⟨φ, ω̂₁⟩ is NOT pinned to eps.** It was pinned only in 'eps' mode during continuation. The claim "p(v) = eps by construction" in ASM_NORM §5 is WITHDRAWN.

## 2. Exact formula (PROVED)
v = ∂_τ x has harmonics v_k = ik x_k (and v_Ω = v_D = 0), so v_{ω,1} = i ω̂₁. p is real-linear, so
  p(v) = Im⟨φ, iω̂₁⟩ = Im(i⟨φ, ω̂₁⟩) = **Re⟨φ, ω̂₁⟩ = Re vdot(φ, ω̂₁)**, with no leading-order qualifier.
At a zero x* we also have Im⟨φ, ω*₁⟩ = 0, so |p(v*)| = |⟨φ, ω*₁⟩|.

## 3. Continuity bound (PROVED, given ASM_NORM §3)
Let v̄ = ∂_τ x̄. p(v) is a real-linear functional of ω̂₁ alone, so
  p(v*) − p(v̄) = Re⟨φ, ω*₁ − ω̄₁⟩,  |p(v*) − p(v̄)| ≤ C_φ sup Ŵ³|ω*₁ − ω̄₁|,
with C_φ = Σ_j |φ_j| Ŵ(z_j)^{−3}. Here Ŵ ≥ 1 on nodes; if the node weights are not ≥ 1, use C_φ exactly as defined. The k=1 term of d is ρ·1·sup Ŵ³|ω₁|, which is ≤ d, and d ≤ ‖·‖_X. So
  sup Ŵ³|ω*₁ − ω̄₁| ≤ d(x* − x̄)/ρ ≤ ‖x* − x̄‖_X/ρ ≤ r₀/ρ.
**Lemma H3.** If NK certifies x* ∈ B̄(x̄, r₀), then
  |p(v*)| ≥ |Re⟨φ, ω̄₁⟩| − (C_φ/ρ)·r₀.
So H3 (p(v*) ≠ 0) holds whenever |Re⟨φ, ω̄₁⟩| > (C_φ/ρ) r₀. Also sign(p(v*)) = sign(Re⟨φ, ω̄₁⟩). ∎
Remarks.
- Both inputs are finite sums over the collocation nodes of x̄ data, and r₀ is the NK output. Nothing new has to be certified beyond x̄ and r₀. The read-off is a single vdot evaluated in interval arithmetic, at the same time as the certificate. It is not a separate run.
- The margin is large. For phiref = q/|q|² with x̄ near the Hopf mode, Re⟨φ, ω̄₁⟩ = O(1) (the old FD orbit measured 0.421, raw scaling), while r₀ ~ 1e-8 (indicative harness value). So the inequality needs only C_φ/ρ ≪ 4e7. §3 of ASM_NORM already allows rescaling φ, and that rescaling leaves the ratio |Re⟨φ,ω̄₁⟩|/(C_φ/ρ) unchanged.
- Rescaling invariance: φ → cφ multiplies both sides by |c|, so the condition does not depend on it.

## 4. Status
- H3 formula p(v) = Re vdot(φ, ω̂₁): PROVED (exact).
- H3 via Lemma H3: PROVED conditional on (i) the certified x̄ and r₀ (MISSING until the NK certificate exists) and (ii) the X-norm containing d with the ρ^{|k|}|k| weight at k=1 (ASM_NORM §2, ASM_YNORM).
- Numerical value of p(v̄) on the current x̄: ESTIMATED (0.421 old FD, raw scaling). It is not read off the production x̄.
- As in ASM_NORM §5, H3 is not an input to the final NK theorem (Z₀ < 1 is verified directly). Lemma H3 only certifies a posteriori that the phase row is transversal at x*.
- No MORNING_RUNS entry. The read-off belongs inside the certificate evaluation and does not close a gap on its own. Directive (user): hand over computation only when absolutely sure, with referee agreement, that it closes the gap.

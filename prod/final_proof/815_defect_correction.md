# 815 — Reframing Z₁: defect correction makes the Kelvin accuracy a convergence question, not a 1e-3 requirement

The NK theorem needs ‖I − 𝒜·DF(x̄)‖ < 1 for *some* approximate inverse 𝒜 and the *true* derivative DF. So far 𝒜 = A
(the one-period map inverse) and Z₁ = ‖A δ‖ with δ the model defect, which forced the Kelvin datum to 1e-3.

Take instead the k-step defect-corrected inverse
  𝒜_k = Σ_{j<k} (I − A·DF)^j · A,   so that   I − 𝒜_k·DF = (I − A·DF)^k = (−Aδ)^k.
Then Z₁(𝒜_k) = ‖(Aδ)^k‖, which → 0 geometrically iff the **spectral radius** ρ(Aδ) < 1, whatever ‖Aδ‖ is.
‖Aδ‖ is large (≈ 1–7, 807) because A is non-normal (σ₁ = 666), but ρ(Aδ) is governed by the size of δ relative to
the spectral gap, not by the transient: with δ ≈ 1–2 % relative, ρ(Aδ) is plausibly ≲ 0.1.

What this needs:
1. DF applied to a vector *exactly enough* — not inverted. In the space-time (Fourier-in-t) form already used for Y₀
   (resw.py: ∂_t ω + u·∇ω − νΔω on the orbit's space-time harmonics), DF·h is a local derivative evaluation of the
   linearised NS on the union domain: no disc/strip splitting, no Kelvin inventory, no closure. Its error is
   truncation-class (like Y₀), and the Kelvin problem disappears from Z₁ entirely: it only degrades A, which the
   correction repairs.
2. Y and Z₂ re-expressed with 𝒜_k: Y(𝒜_k) ≤ Σ‖(Aδ)^j‖·‖A r‖, Z₂(𝒜_k) similarly — finite factors (1 − ρ)⁻¹-type
   once ‖(Aδ)^j‖ decays; the split-norm accounting of 798–805 carries over to A, and the extra factor is the
   geometric sum.
3. A measurement of ρ(Aδ) (power iteration with A and a δ proxy — lagged vs inline Ψ', 807) to confirm < 1.

If ρ(Aδ) ≈ 0.1, k = 3–4 corrections give Z₁ ≲ 1e-3·‖Aδ‖⁴ ≈ small and the budget is decided by Y and Z₂ alone
(803/805: at threshold, α₂ ≈ 10–12), with the geometric factor 1/(1 − ρ) ≈ 1.1 on Y and Z₂.
Next: measure ρ(A·ΔΨ') by power iteration.

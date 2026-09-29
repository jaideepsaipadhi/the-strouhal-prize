# ASM_YNORM_K0DTN — Y4 weight on the k=0 ω-DtN row (item asm-ynorm-k0-dtn-weight)
Pure math. No runs. No MORNING_RUNS entry. Directive (user): hand over computation only when absolutely sure, with referee agreement, that a small computation closes the gap. Nothing here needs one.

## 1. Decision: use Ŵ (not Ŵ²)
The k=0 ω-DtN row is g₀(θ) = ω₀(R,θ) − (Λ₀ ω₀)(θ) − (data), a TRACE condition on ω₀. The X-component is e = sup Ŵ|ω₀| (or |ω₀|_{C^α_Ŵ} under R-b), and nothing controls Ŵ²|ω₀|. Rule of ASM_YNORM §2: a row carries the X-weight of its field. So Y4₀ = sup_θ Ŵ(R,θ)|g₀(θ)|. This matches ASM_NORM_RB (Y4) line 20, which already adopted it. This file supplies the justification and the scaling.

## 2. Why Ŵ² cannot be justified via the divergence-form k=0 row [PROVED, elementary]
The Ŵ² in Y2 weights the FLUX G in g₀ = ∇·G. It does not weight ω₀. The only boundary row that inherits Ŵ² is the conormal flux row
  G·n = ν∂_rω₀ − (U·n)ω₀ + ...   on r = R.
(a) The DtN row as posed is a Dirichlet/trace row, not a conormal row. The two are different rows and give different Jacobian blocks.
(b) Suppose it were recast as a conormal row. Then it contains (U·n)ω₀ with |U·n| → |cos θ| ≈ 1 at r = R. Bounding it in Ŵ² needs sup Ŵ²|ω₀| ≤ Ŵ(R)·e. Under R-b, b₀ (∇ω₀ in Ŵ²) is dropped, so ν∂_rω₀ is not controlled either.
So Ŵ² would make the row block of DF(x̄) cost an extra factor sup_θ Ŵ(R,θ). That factor is finite because R is fixed, but it is spurious. Ŵ² is REJECTED.

## 3. Effect on A / Z₀ scaling [PROVED; numbers hand-verified]
On r = R = 100 with h = 1: Ŵ(R,θ) ranges from √101 = 10.05 (θ = 0) to √202 = 14.21 (θ ≥ ~π/2, where R−x₁ ≥ 1). Old/new row-weight ratio: Ŵ ∈ [10.05, 14.21].
Changing the weight is a diagonal rescaling S of one Y-row block: ‖·‖_new = ‖S⁻¹ ·‖_old, with S = Ŵ(R,·) acting by multiplication.
- DF(x̄) row block: its norm drops by up to ×14.21 (and is now bounded by the trace fact t₀ ≤ e with constant 1 on the ω₀ part).
- A (computed consistently as an approximate inverse, A_new = A_old·S⁻¹ ... i.e. the same operator measured in new norms): its column-block norm can RISE by up to ×14.21 (at worst ×Ŵ_max).
- Z₀ = ‖I − A·DF(x̄)‖_{X→X} is INVARIANT. The product A·DF does not see the Y norm. No change.
- Y₀ bounded directly as ‖A F(x̄)‖_X: invariant. The crude form ‖A‖·‖F‖: the F k=0-DtN residual drops by ≥×10.05 while ‖A‖'s column rises by ≤×14.21. Net factor ≤ 1.41 (= 2^{1/2}, the circle ratio of Ŵ), and only on that block. Prefer the direct ‖A F‖.
- Z₂/Lip: the k=0 ω-DtN rows are Ω-free and affine (ASM_YNORM Y4), so they contribute 0 to Z₂ in either weight. No change.
Net result: the correction is consistent, it leaves Z₀ and Z₂ unchanged, and it costs at most √2 in the crude Y₀ bound for that block.

## 4. Remains
Nothing for this item. It is tied to the open blocker ASM_N57B (e-bound false with Ŵ in both X and Y; ‖A‖ = ∞). If repair R1 (uncapped W² on the k=0 flux row) is adopted, re-check whether the k=0 DtN row should likewise go to W (uncapped). Same argument, with factor W(R)/Ŵ(R) ≤ 1 on r = R because Ŵ ≤ W.

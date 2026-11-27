# 538 — Lemma 2 (tail creation) for the local cut: the three creation rates, the choice of V, and the corrected buffer size

## Smooth cutoffs, not sharp projectors
- Band/tail use a smooth partition, χ_N(H) + χ_T(H) = 1, with H = −Δ + V(r) and χ supported around H ≈ 0 with |χ′| ≤ 2/V₀(r).
- Helffer–Sjöstrand needs smooth f. With it, ‖[χ(H), A]‖ ≲ C_χ·‖H̃^{−1/2}[H, A]H̃^{−1/2}‖, where H̃ = H + V₀, for A = L's parts.
- C_χ is an explicit O(1) constant from the almost-analytic extension (Davies, *Spectral Theory and Differential Operators*, §2.2).

## The cross terms of d/dt ½‖y_T‖² = ⟨Ly_T, y_T⟩ + ⟨Ly_N, y_T⟩, and their creation rates

| source | commutator | rate (1/time) | max on the orbit |
|---|---|---|---|
| viscous: ν⟨∇y_N, ∇y_T⟩ = −ν⟨V y_N, y_T⟩ | [χ(H), V] ~ (∇V·∇ + ΔV)/V₀ | ν√V·\|∇ log V\| | **0.53** |
| advection: the free stream U∞·∇ | [−Δ, U∞·∇] = 0; [V, U∞·∇] = −U∞·∇V | \|U\|·\|∇ log V\| | **0.78** |
| advection: the variable part, and stretching | 2∇U:∇∇ + ΔU·∇, sandwiched by H̃^{−1/2} | \|∇U\| | 6.5 (wall), 0.3 (r = 8), 0.05 (r = 47) |

- **The cell-Péclet rate |U|κ of 528 does not appear.** H is built from −Δ, which commutes with U∞·∇. Only the slowly varying V breaks
  this, at rate |U||∇ log V|.
- **Design rule for V:** a monotone envelope from the wall outward, with a log-slope cap |∇ log V| ≤ 1/r. Both off-diagonal rates are then O(1/r)
  and O(1) at most near the body. A sharper V, with strain peaks unsmoothed, would make them large. A smoother one, with cap 0.5/r, inflates the
  band to 4.5–8.5e4 (tested).

## Buffer condition
Tail decay at the buffer cut must beat creation into the far tail with factor about 1.6 (535):
  ν′κ′² ≥ 1.6·(|∇U| + |U||∇ log V| + ν√V|∇ log V|) + S_eff + ρ₀, i.e. V′ = 2(1.6·creation + S_eff + ρ₀)/ν, smoothed the same way.

| | ρ₀ = 0.25 (1 period) | ρ₀ = 0.06 (4 periods) |
|---|---|---|
| band N | 2.0e4 | 9.7e3 |
| buffer N′ (with the corrected creation) | **4.3e4** | **3.5e4** |
| buffer m_max | 243 | 195 |

Both still fit the existing integ6c export (MM = 256, nb = 177).

## Statement (Lemma 2, local)
For y₀ ∈ Ran χ_N, the far-tail part of the period map satisfies
  ‖χ_{T′}(H′)Φ(T, 0)y₀‖ ≤ C_χ·sup_{s≤T}‖χ_{N′∖N}y(s)‖·sup_x[creation(x)/ρ′(x)]·(1 − e^{−ρ′_min T}),
with creation/ρ′ ≤ 1/1.6 by construction of V′. **So the far tail is bounded by C_χ/1.6 × the buffer content ε_buf.** The buffer content is a
computed quantity from the validated buffer integration.

## Left open
- C_χ explicit. This is a fixed function of the chosen cutoff, computable once.
- The boundary terms at the wall in Helffer–Sjöstrand. The wall condition (no-slip, y = 0) makes H's domain Dirichlet. The commutator with U·∇
  has no boundary term because U = 0 on the wall. The commutator with V has none either, as long as V is smooth up to the wall, which it is,
  being flat at r ≤ the strain peak.

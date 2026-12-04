# 745 — Drop the Schur map: shoot on the extended one-period map E. One period per matvec, no Picard, no factorization.

## Why
The NK operator so far is the Schur map Ψ: the disc map with the exterior made periodic by Picard over ≈ 16 periods. A matrix-free NK on Ψ
(743) therefore costs ≈ 16 disc + strip periods per matvec. 697's interface factorization brings that to ≈ 2–3, but it needs a low-rank
precompute of (I − L)⁻¹ and is a sizeable build.
The extended map E: (Y, carry) ↦ (y_T, carry_out) of 744 (floqc.py) costs **one period per matvec, ≈ 64 s on 2 cores**. Its fixed points
are exactly the periodic orbits: Y = y_T, with the carry (strip state, emissions, Γ record, m = 0 forcing, Q table) equal to its own
one-period update. That is the periodicity the Schur map imposes by Picard. So NK can be posed on

  **F(X) = E(X) − X,  X = (Y, z₀, emg, GK, F_{m=0}, Q),  dim 337 592 (real).**

The adjoint of E is 728's period_adj with Y₀ ← y_T chained in (the same dot-tested pieces).

## The spectrum of DE (744) for I − DE
| multipliers | origin | treatment |
|---|---|---|
| 1.676 e^{±2πi·0.199}, 0.967 e^{±2πi·0.388}, 0.957 | Γ-record / m = 0 edge-solver loop | harmless for I − DE: \|1 − μ\| = 1.66, 1.85, 0.043 |
| **1.000 ×2** | Γ record (87–92%), plus strip z₀ and Q table | **must be bordered**, like the phase: an invariant (circulation conservation, Kelvin) or a bookkeeping gauge of the record. Identify which and add the matching constraint |
| 0.994, 0.982, 0.964, 0.942, … | Im(m = 0) disc dofs (unphysical) | restrict X to the real subspace |
| 1 (phase) | time translation | border, as before |

After bordering three neutral directions and restricting to real fields, the smallest |1 − μ| is the 0.957 mode, so ‖(I − DE)⁻¹‖ ≳ 23.

## Cost of the matrix-free NK on E (743's construction with M → DE)
- deflation of the slow and unstable set: r ≈ 20, Arnoldi on DE and DE\*, ≈ 100 matvecs;
- Z₁ = ‖(DE·Q)^N‖, N ≈ 8: Lanczos ≈ 25 × 2N = 400 matvecs;
- b: ≈ 400 matvecs;
- Z₂: ≈ 150.
**≈ 1.05e3 period matvecs ≈ 19 h wall on this machine (≈ 37 CPU-h), against 1.8e3 CPU-h for the dense route: ≈ 50×.**
No dense columns, no kept-space truncation, no Picard, no factorization precompute.

## What changes elsewhere
- **Y** must be measured for the extended residual: disc (as now) plus the strip and exterior periodicity residuals. These already are the
  strip / gluing / far pieces of 723/732/733, now as components of F(X).
- **Norm on X**: vorticity L² on Y (740), and the matching vorticity norms for the strip state z₀. The emission, Γ and Q records are linear
  functionals of the states, so they can be weighted by the operator norms of their source maps.
- **Z₂** acts only through the disc and strip nonlinearities, as before.
Next: identify the two μ = 1 directions (a circulation functional test), then the deflated-Neumann driver on E.

## The two μ = 1 directions identified (mu1.py)
- Both eigenvectors carry a Γ record GK(t) that is one sinusoidal cycle per period (≈ −0.08 → +0.095 → −0.09), i.e. d/dt of the orbit's
  circulation record: **the phase (time-translation) mode**.
- The two ARPACK vectors are nearly parallel: cos angle 0.947. That is a **defective Jordan block at μ = 1**, not two independent neutral
  modes. It is the standard structure for a period map with a fixed period: the generalised vector is ∂/∂Ω, the period direction.
- Treatment: the usual bordering with the period as an extra unknown plus a phase condition, as the Schur route already does. **No new
  invariant (Kelvin or gauge) needs bordering.**
So the extended-shooting NK needs exactly what the old one did: phase + period bordering, plus the restriction to real m = 0 coefficients.

## 746: adjoint of E built and validated
floqc.Eadj / EmvT: 728's period_adj with the carried states replaced by their m = 0 forcing profiles (m0T_F), and Y₀ ← y_T chained. Fill
and pack transposes included.
Dot test on random 337 592-vectors: ⟨E v, w⟩ = ⟨v, Eᵀw⟩ to **1.8e-13**. Forward 69 s, adjoint 108 s.
Started: Arnoldi on Eᵀ (left Floquet vectors, k = 20), for the spectral projector Π of the deflation.
Left Floquet vectors (floqcT.py, Arnoldi on Eᵀ, 149 matvecs): the spectrum agrees with the right one to all printed digits (1.6763 pair, 1 ×2,
0.9937, …, 0.7979), a second consistency check on Eᵀ. Deflation set for nkmf (|μ| > 0.6, physical, non-phase): 1.676 pair, 0.967 pair, 0.957,
0.884 pair, 0.815 pair, 0.798, plus the phase Jordan block.

## 748: the spectral (oblique) projector is unusable here. Switching to the Schur form.
- The first nkmf run, with the oblique projector Π = V(WᴴV)⁻¹Wᴴ, gave ‖(EQ)²‖ ≈ 3e26.
- Diagnosis: the left eigenvectors are the conjugates of the Eᵀ eigenvectors, so the pairing is wᵀv, not wᴴv. With that fixed, the cosines
  |wᵀv|/(|w||v|) are only 3e-5 to 9e-3 in the packed Euclidean norm (0.957 mode: 5.4e-5). Eigenvalue condition numbers are therefore
  1e2–3e4: the coupled map is strongly non-normal in this coordinate scaling, and an oblique deflation multiplies everything by that.
- Fix: use the orthogonal projector P = UUᵀ onto the right invariant subspace (Schur form). U is invariant, so P⊥EP = 0 and
  (P⊥EP⊥)ⁿ = P⊥EⁿP⊥. The inverse is block-triangular, A = [[(I − T₁₁)⁻¹, (I − T₁₁)⁻¹T₁₂(I − T₂₂)⁻¹], [0, (I − T₂₂)⁻¹]], with T₂₂ = P⊥EP⊥
  handled by Neumann. Only orthogonal projections appear, so no condition numbers enter. Left vectors are not needed at all.
- Deflation basis: dim 13 (5 pairs/reals + phase, Im(m = 0) excluded). Rerunning ‖(P⊥E)²‖ and ‖(P⊥E)⁴‖ now.
- Caveat: the packed Euclidean norm mixes Y with carry blocks of very different scales. The real NK norm (vorticity L² on Y and z₀, weighted
  records) has to be fixed before the numbers are final.

## 748 result: ‖(P⊥E)²‖ = 1.21e4 in the packed Euclidean norm (Lanczos, 75 min)
With the orthogonal Schur deflation (dim 13), the two-period map on the complement has norm 1.2e4. In this coordinate system the Neumann
series does not converge.
This is a property of the coordinates, not yet of the operator. The packed vector stacks:
- ψ-basis coefficients of Y;
- strip vorticity samples z₀;
- emission and Γ scalars;
- m = 0 forcing profiles F;
- complex Q-table entries.
Their natural scales differ by orders of magnitude, and E moves mass between blocks: for example, a unit F profile feeds the m = 0 edge
solver, which sets A₀ and hence Y. A Euclidean norm then reports huge "growth" from block rescaling. The 1e2–3e4 eigenvalue condition
numbers above come from the same source.
**The extended-shooting route cannot be costed until the NK norm on X is fixed.**
- Y in vorticity L² (740), via the per-m Cholesky factor of G_W;
- z₀ in grid vorticity L²;
- each derived record weighted by the operator norm of the map that produces it from (Y, z₀). Then records cannot be large unless the
  states are, and the norm is equivalent to the state norm on the invariant graph of the record maps.
The k = 4 run was stopped; it measures the same artefact.

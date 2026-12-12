# 846 — Γ = ∂g/∂c (coupled exterior derivative, Ω fixed) and Γᵀ: built, dot test 2e-5

Chain (scripts/a412/gstage.py, driven by gdrive.py):
  δc → δP (gal point values, gpts.E, 844)
     → δd = prep_P δP (inflow, nudging, lateral data; cpl_jax, 845)
     → δy (tangent W, 843), with the W self-coupling through Biot–Savart (W sources feed W's own lateral data, prep_Y), solved by Picard
     → δg = post_P δP + post_Y δy (closure rows, 845).

The transpose runs the same chain backwards: vjp of the affine maps, the transposed W solve, and gpts.Eᵀ.

Engineering constraints met:
- **Memory cgroup ≈ 6.3 GB.** The W solver with all six street LUs (5.3 GB) and the gal/coupling side can't share a process, so every stage runs in its own process and passes data through npz files.
- **Biot–Savart transposes.** linear_transpose of the 500k-source chunked BS kept every chunk's log-kernel as a residual (≈ 25 GB, OOM). Instead the scan body is jax.checkpoint-ed and the transpose comes from vjp of the affine map: peak ≈ 1.8 GB.

Self-coupling Picard (forward, random δc of size 1e-3): change 2.4e-1, then 2.7e-3, then 6.9e-5. The BS self-coupling is a 24 % effect on δy, but it contracts by about 100× per round.

Cost per application:
- Γ ≈ 18 min: C stages 20 s–3 min; W solves about 2.7 min each (≈ 75 GMRES its; info flags the 1e-10 target, not divergence).
- Γᵀ ≈ 25 min.

**Dot test** ⟨w, Γδc⟩ = 3.4912931 vs ⟨Γᵀw, δc⟩ = 3.4912172, relative 2.2e-5. That is consistent with the truncated Picard (3 rounds forward, 4 backward) and the f32-LU GMRES floor, and is not a structural mismatch.

Not yet in Γ: the Ω column (κ_k, Φ_k, ikΩ in W; Ω in the closure rows). It is one extra direction, by FD of the coupling or jvp in Om.

With Γ, DF_true = J_gal − E_rows·Γ is available both ways (J_gal and its transpose from 837). Next: measure Z₁ = ‖I − 𝒜·DF_true‖ for the Floquet A (via its space-time image) or for the space-time preconditioner with a low-rank correction. Cost now: one DF_true application ≈ 18 min, dominated by the W solves.

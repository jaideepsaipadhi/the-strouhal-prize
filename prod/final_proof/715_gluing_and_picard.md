# 715 — The gluing residual computed from the measured mismatch, and the closure Picard loop restarted (memory fix: GAL_PC_BLOCKTRI)

## Gluing residual (glue.py)
Put the row-A mismatch δg into the disc as an interior-harmonic correction δψ_m = δg_m (r/R)^{|m|}/(2|m|) (m = 0: δg₀ ln(r/R)), switched on by a
C² ramp χ over [R − d, R]. δψ is harmonic, so ω_c = Δ(χδψ) lives on the annulus. Writing Ū·∇Δ(χδψ) = Δ(Ū·∇(χδψ)) − [Δ, Ū·∇](χδψ) gives
  ‖F_glue‖_{V′} ≲ U‖u_c‖ + kΩ‖χδψ‖ + ν‖ω_c‖ + (|∇Ū|, |∇Ω̄| terms, small at r ≈ 48 off the wake).
| closure pair | d = 2 | d = 4 | d = 8 | d = 16 | largest |δg| |
|---|---|---|---|---|---|
| g(W₁) vs g48_M176 (orbit's closure) | 8.0e-4 | 7.0e-4 | 6.8e-4 | 7.3e-4 | 3.4e-5 at **k = 0, m = 129–131** |
| g(W₂) vs g(W₁) (after one re-solve) | 3.3e-4 | 2.7e-4 | **2.5e-4** | 2.6e-4 | 1.8e-5 at k = 0, m = 2–4 |
Reading:
- The first mismatch was mostly an artefact: g48_M176 was g48_sec **padded with zeros for m > 128** (pure DtN), while W supplies real wake
  data there. The re-solve removed it.
- The second is the genuine Picard defect of the closure loop. The ratio of ~2.6 per round says three more rounds should bring the gluing term
  under 1e-5. Round 3 is running.
- The kΩ‖χδψ‖ term grows with d (more area), and U‖u_c‖ falls with d, so d ≈ 8 is about optimal.

## Re-solving gal with g(W) on this machine
The bm = 1 Oseen PC build peaked at ~6.4 GB (OOM in f64 and f32, any restart). bm = 0 fits but GMRES stalls (rel 0.996 after 300 its).
**GAL_PC_BLOCKTRI = 1 + f32** (doc 506) peaks at 4.6 GB and works: Newton 2.9e-4 → 2.9e-5 → 9.7e-7 (3 its, ~50 min with restart 40).
New orbit: /tmp/R48M176b/orbit.npz (Ω = 0.3831588, Cd 1.405210).

## Y status
disc 1.5e-5 (712) + gluing 2.5e-4 → (Picard) + W discretization (unknown). The budget is Y ≲ 1e-4 (with Y₀ ≤ bY). The gluing term
must come down ~10× more, and the loop is converging, so this is a matter of rounds. Note: the closure Picard loop changes the orbit, so 712's disc
Y has to be recomputed on the final orbit (it should be about the same).

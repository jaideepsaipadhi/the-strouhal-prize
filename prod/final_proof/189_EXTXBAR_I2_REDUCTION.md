# 189 — EXT-XBAR unblocked (orbit on r ≤ 200) and the I2 reduction to one transmission problem

## 1. The blocker: a mean flow on r ∈ [100, 200]
**Code change (v37, backups *.bak_v37):** the gal outer radius was hard-wired to 100 only in the mesh builders; the core (R =
basis.nodes[-1]), the closure rows (gal_bc.closure_for(M, R, …)), the PC and the defect all already take R from the basis. New env
**GAL_R** (default 100 — behaviour unchanged): gal_core.make_elems → uniform_geometric(E, GAL_R); gal_dns.make_basis likewise.
**Smoke tests (sandbox, full DNS → Newton pipeline, NOT physics):**
| run | status |
|---|---|
| GAL_R = 100, 8,6,8,2 (reference) | PASS, Newton |R| 7.1e-10 |
| GAL_R = 200, 8,6,8,2 | Newton STALL at |R| 1.47 (8 elements on [1,200] too coarse) |
| **GAL_R = 200, 10,6,8,2, S0_TEND 1600** | **PASS, Newton 4.7e-3 → 5.0e-4 → 4.9e-6 → 4.1e-10 (quadratic)** |
So the whole pipeline runs at R = 200; the only requirement is enough elements (E ≳ 19 keeps the R = 100 element ratio).
**Pod command (below) produces x̄ on r ≤ 200** — the input H1/H3 need, and a candidate final domain.

## 2. I2 reduces to a transmission problem on a bounded annulus
Observation: in the hybrid design the r^α weight only matters on unbounded sets. On r ≤ R₀ it is equivalent to the unweighted norm with
constants 1 ≤ r^α ≤ R₀^α (= √200 ≈ 14.1 at α = ½). Hence:
- **H4′, H5, H8 inside r ≤ R₀ are standard bounded-domain estimates** (2-D Ladyzhenskaya ‖g‖₄⁴ ≤ ½‖g‖²‖∇g‖², PROVED elsewhere in the
  corpus, with an explicit R₀^α factor; H4's weighted-Riesz constant 1.6963 is then only needed for data crossing R₀).
- **For r ≥ R₀ the k = 0 problem, its nonlinear terms (Z2_00, k=0×k≠0 multipliers) and the Reynolds-stress coupling are group A's
  (constants in memory: Γ 1.86, Γ_g 4.68, Γ₁ 3.39, b0_A 29.2, Z2_00 ≈ 2.4 at R₀ = 200, D = 1.55).** The log divergence of 186/187 is
  the whole-plane Stokes paradox; group A's similarity norm is exactly the tool that handles it (OU/Hermite far wake, flux mode as the
  A1 border).
- **What is left is one transmission problem at r = R₀** (H1 + H3): the inner steady k = 0 linearisation on [1, R₀] (Dirichlet at r = 1),
  coupled at R₀ to group A's exterior inverse through (a) the flux/momentum mode (A1 scalar border, A3 flux formula) and (b) the
  interface traces (group A needs the interior certificate to output ‖L_int⁻¹‖, s enclosure, traces at R₀ for |y| ≤ 22.6, Q(R₀) + σ,
  and E_int; memory: round-7 interface list; E_int back-reaction ≈ 0.265·sup‖φ₁‖ was flagged as possibly binding).
- **H9 in this frame (Fix(S) parity, gal_fourier: (Sc)[k,m] = s(−1)^k c[k,−m], s = −1 for ψ):** at k = 0, c[0,m] = −c[0,−m], so ψ₀ is odd
  in θ: the **m = 0 constant is killed** (c[0,0] = 0) and of the m = ±1 pair only the **sin θ** combination survives (the cos θ / lift
  dipole is killed). The surviving tail sin θ·r^{-1} is the streamwise (drag-direction) dipole, i.e. the momentum-flux mode — group A's
  A1 scalar border. So the 3-mode border reduces to the 1-dimensional A1 border already in group A. H9 → REDUCED (requires the k = 0
  data to be in Fix(S) — true for the Galerkin orbit by construction; the unresolved PHASE_BORDER parity flag from night round 1 must be
  checked against this).

## 3. I2 status after this reduction
| item | status |
|---|---|
| EXT-XBAR (mean flow to 200) | **UNBLOCKED**: GAL_R code path + passing R = 200 smoke; pod run queued |
| H1 + H3 (inner k=0 solve on [1, 200] + transmission to group A) | OPEN — now a concrete finite computation once x̄(r ≤ 200) exists |
| H2 (group A beyond 200) | constants proved; write-up items open (C_mr, IMS, interval versions) |
| H4′, H5, H8 | REDUCED to bounded-domain Ladyzhenskaya with R₀^α ≤ 14.1 inside + group A outside |
| H9 | REDUCED to A1 flux border + Fix(S) (lift pair vanishes); Fix(S) parity check OPEN |
| H11 certificates | OPEN |
| weighted numbers of 188 (σ₇ ≈ 80) | superseded in spirit: inside R₀ use unweighted gluing (σ₇ ≈ 21–24, 184) × R₀^α-equivalence, or rerun loop2 at R_D = 200 |

## 4. Pod commands (R = 200 orbit; ~same cost as the R = 100 S0–S2 run, ≈ 7–9 h)
    cd /workspace/scripts/gal
    GAL_R=200 WORK=/workspace/gal_run_R200 S0_LAYOUT=19,10 S0_TEND=4000 S1_SIZE=19,10,48 S2_LAYOUT=19,14 S2_M=160 \
      TOL2=3e-10 nohup bash run_gal.sh > /workspace/gal_run_R200.out 2>&1 &
    # monitor: tail -3 /workspace/gal_run_R200/run_gal.log ; ls /workspace/gal_run_R200/stamps
(Copy the patched gal_core.py and gal_dns.py first — they are in the new bundle.)

## Referee 189 (supersedes the text above where they conflict)
- Code ACCEPT. **Bug found and FIXED:** defect_dd.py hard-coded the k = 0, m = ±1 Oseen source as ∓100i (= 2R·sinhat only at R = 100);
  now srcB = T["R"]·(∓i) (backup .bak_v37; test_defect_dd 37/37 at R = 100). DTN_EXACT_MIN = 350 was calibrated at R = 100 (≈495 at
  R = 200); M = 160 uses the symbol DtN either way, but its residual must be re-read from mr_study at R = 200. **Never run S3/doc80 with
  GAL_R = 200** (doc80 nodes are fixed tables). "UNBLOCKED" = float Newton path only.
- (a) AMEND: not cosmetic — quadratic H5/H8 bounds lose R₀^α…R₀^{2α} (×14…×200 at R₀ = 200, α = ½), and Ladyzhenskaya on [1, R₀] with a
  live trace at R₀ needs an extension/cutoff constant + commutator terms. H4′/H5/H8: REDUCED to bounded-domain estimates WITH these losses (OPEN to evaluate).
- (b) Parity algebra ACCEPT (c[0,0] = 0; only sin θ at m = ±1; the data share the parity). **Identification REJECTED:** sin θ·r^{-1} = y/r²
  is the potential doublet (no force), not the flux/drag mode (which is the θ-sawtooth in all sin mθ, ∝ 1/m, and the free m = 0 flux dof).
  **H9 → OPEN, reduced to a 1-mode border (the sin θ doublet tail)** — the m = 0 constant and cos θ are killed by Fix(S).
- (c) E = 19 heuristic (10 passed); at R = 200 the wake half-angle is 1/√2 smaller → M ≈ 1.4× the R = 100 value for equal wake
  resolution: M = 160 is fine for H1's linearisation point, but a production x̄ at R = 200 needs M ≈ 380. Memory ×≈1.4 plausible.

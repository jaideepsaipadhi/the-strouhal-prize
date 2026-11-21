# 474 — Certificate side, consolidated (supersedes the sizing in 456 §4; structure per 468–472)

## Structure

1. **Floquet reduction plus phase bordering.** From 456 §1. Status: [P].
2. **Zones.**
   - **Z1 (Dirichlet annulus 1 < r < 7).** Velocity L². Slow space from the Young-split count (464), with the rigorous strain envelope (465).
   - **Z2 (7 ≤ x ≤ X ≈ 100).** Weighted vorticity with η ≈ δ = 0.05 and Biot–Savart properly conjugated (470). Slow space uniform in continuous time (466).
   - **Z3 (x > X).** Group-A periodic slave (Theorem A). This needs R0 ≥ 67, and in practice ≥ 100 (472).
3. **Coupling.**
   - Far→near: multipoles, n₀ ≈ 20 + ηL/ln 2.
   - Z3→Z2: low-rank BS compression, about 30–36 functionals at 1e-3–1e-4 (471).
   - Glue / Schwarz: H4. **[O]**
4. **Woodbury remainder.** Multi-shoot with step τ ≈ 0.01. Per-step contraction lemma (469), [C]. The Neumann series is computed on the ranges of F, and only the tail is bounded (468).
5. **NK norm.** Unweighted. The weight conversion costs exp(γηL/(γ+δ)) ≈ 33 at δ = 0.05 (472).

## Size and cost at the working point δ = 0.05, b = 7, X ≈ 100

| quantity | value |
|---|---|
| slow modes | n_near ≈ 39 (rig.) + n_mid ≈ 16 (union) ≈ **55** |
| periods per column | K ≈ 15 (decay) + transit ≈ 5.5 → **≈ 20** |
| forward + adjoint | **≈ 2.2·10³ validated period-integrations** |
| Z3 slave solves | 30–36 plus multipoles; cheap, no monodromy |
| b inflation from the weight | ≈ 33 |
| dense Schur | small (n·S cyclic; reduces to n × n via transfer products) |

## Status of every item

| item | status |
|---|---|
| near count (Young split, closed radial tail, C_h explicit) | [P] modulo intervals |
| strain envelope (polynomial × trig, one-sided EZ) | [P] up to float rounding; + C·r_NK at the end |
| mid continuous-time slow space | [N], design-complete. Rigour needs the 467 exact kernels: Gauss-node fields, analytic BS |
| weighted mid counts at η = δ | [N] |
| per-step contraction lemma | [C]; needs explicit κ and c from envelopes |
| Neumann tail prefactor | [O], bookkeeping |
| Z3 → Z2 low-rank compression | [N]; rank numerically 30–36 |
| H4 (Schwarz / glue at b = 7) | [O], structural |
| C_emb rigorous | [O]; Stokes-only, orbit-independent |
| far-wake Theorem A items | per ledger |
| validated integrator (forward + adjoint, multi-period, zone-weighted defect bounds) | [O], the build |
| orbit residual Y | **blocking**: the W street is EM-sensitive at 1% (473) |

## Order of work from here

1. **Orbit side.** Exact lateral Robin condition in W, then re-loop, then the EM-convergence test. This sets Y.
2. **H4.** The only structural [O] on the certificate side.
3. **The integrator, with the 467 mid-zone kernels.** Mechanical once 1 and 2 are settled.

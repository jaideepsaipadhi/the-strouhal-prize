# 787 — One coupled period 68 s → 42 s: the JAX m=0 solver and drive were the bottleneck, not the disc

Profile of cpladj.period_fwd (one period, 164 steps): 68.7 s total, of which
- m0run_jit 32 s (29 s of it in vmap(forcing_j) over 165 disc states);
- drive_jit 8.6 s (0.052 s × 164; dense EVW of the sparse 3715×688 inflow interpolation);
- the C disc (DC.step) 26.8 s; the strip 3.4 s.

Replacements, identical math:
- `m0np.py`: numpy m0run. All 165 forcings in one batched GEMM over the disc basis, the time harmonics of the
  base as one (K × n_k) product, CSR matrices for the 1-D CN step. 4.05 s; agrees with the JAX version to
  6.2e-14.
- numpy drive in cpladj with the sparse EVW. 0.015 s/call; agrees to 2.5e-16 / 1.0e-15 / 3.6e-15 on (zD, u_e, v_e).

Both are on by default (env M0NP=1; M0NP=0 restores JAX). The adjoints are unchanged, still the JAX vjp of the
same functions, so the dot tests stand. Whole-period check, two periods from a random state: numpy vs JAX
agree to 1.03e-12.

Result: one period 42.1 s, now dominated by the disc (27 s). A Picard-closed Ψ application (16 periods) goes from
≈ 18 to ≈ 11 min; psi_adj will gain similarly once its m0T/drive transposes get the same treatment. The next ×10
needs 697's factorization, which removes the repeated disc runs inside the records loop. Its cost is now
disc-only: G_tr sketch ≈ 300 disc runs × 27 s ≈ 2.3 CPU-h once.

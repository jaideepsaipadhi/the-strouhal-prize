# 148 — Pipeline follow-up (b): an inner solver for the per-k Oseen blocks that does not factor them (round v27)

Code: `scripts/gal/gal_pcmf.py` (new), `scripts/gal/tests/test_pcmf.py` (new, 5 tests, all pass). gal_pc.py is unchanged.
Operator: B_k is the same per-k time-mean Oseen operator that gal_pc `oseen` bm=1 inverts. It has the free-stream m↔m±1
coupling at every radius and exact r=100 closure rows, with the low-rank DtN part applied as an operator.
Test 1 checks B_k against `OseenPC._solve_k` to 1e-12.
State: the real Re=65 orbit `pol_k16` (|R| 5e-11). Its time mean is used exactly, with K truncated to 2; blocks k ≤ 2
do not depend on K. Size 16,10,48 (n=129, N_k=12 513); M=24 is included for trend.
The comparison is `oseen` (exact per-k LU), which takes 1 iteration.

## Preconditioners tried (right-PC FGMRES on B_k, rtol 1e-8; iteration counts to reach 1e-2 / 1e-4 / 1e-6 / final)
| inner PC | k=1 | k=0 |
|---|---|---|
| (a) per-m radial blocks (bjm) | stalls at 0.14 after 150 | – |
| ADI: radial lines ∘ rings ∘ radial lines | stalls at 0.64 | – |
| ring, no overlap (element × all m, symmetric multiplicative) | 64/–/–, 9e-4 @150 | stalls at 0.11 |
| ring, no overlap, 3 sweeps | 79/142/–, worse | – |
| ring, 2 elements per block, no overlap | 34/133/– | – |
| ring + exact m-coarse \|m\|≤8, no overlap | 45/78/105/**129** | – |
| **ring, overlap 1 element** | 8/26/36/**44** (M=24: **42**) | 59/92/109/**124** |
| **ring overlap 1 + m-coarse \|m\|≤4** | 8/14/20/**26** (M=24: **25**) | – |
| ring overlap 1 + m-coarse \|m\|≤8 | 7/13/19/**25** | 31/59/78/**94** |
| ring overlap 2 | 7/15/21/**27** | – |
| ring overlap 2 + m-coarse \|m\|≤8 | – | 16/44/62/**77** |

Findings:
- The m±1 coupling has to be inside every block. This matches the gal_pc VERDICT.
- Radial coupling needs overlap of at least one whole element. Sharing only the C² vertex dofs is not enough.
- The counts do not depend on M between 24 and 48.
- k=0 (steady Oseen, no ikΩ shift) is 3–4× harder than k=1.

## Memory and cost at production (`python3 gal_pcmf.py memory SIZE`, overlap 1, m-coarse 4)
One ring block covers 3 doc80 elements (w ≤ 195 radial dofs × nm). Its band LU stores nm·w·5w entries. For doc80:

| size | ring factors, all k, f32 | per k | O(n) "rebuild" mode (one block live) | refactor flops per k |
|---|---|---|---|---|
| doc80, M=270, K=28 | 658 GB | 22.7 GB | 4.4 GB total | 2.5e12 |
| doc80, M=603, K=25 | 1 317 GB | 50.6 GB | 6.8 GB total | 5.6e12 |

The matrix-free operator itself is O(N_k) and small: the mean modes |d| ≤ 1 at quadrature points, 0.02 GB. The inner
Krylov space is 0.5 GB / 1.2 GB.
- **Rebuild mode (memory O(n)):** each application of the PC refactors every block. Per outer iteration that is
  about 29 k × 40 inner iterations × 2.5e12 ≈ 3e15 flops, roughly 1.5 h on 64 cores. That is not feasible.
- **One-k-at-a-time mode:** factor k once per outer application and reuse it across the inner iterations.
  - Memory is 22.7 GB + 4 GB at M=270, which is at the limit of the ≤30 GB budget. At M=603 it is 50 GB, so it does not fit.
  - Time is about 7e13 flops for the factorizations plus 8e13 for the inner work, roughly 5 min per outer iteration.
  - The outer solve needs 120–210 iterations with `oseen`, because the harmonic coupling is dropped. That puts one
    Newton step at about 10–15 h.
- Compared with `oseen` (5.3 TB), the ring solver is about 4 orders of magnitude cheaper in memory. It is still
  not O(n) at acceptable cost, because the ring blocks inherit p≈64: fill grows as w² ~ (3(p+1))².

## Status
| item | status | evidence |
|---|---|---|
| matrix-free-class inner solver that converges on the real Jacobian | **CLOSED (demo size)** | table above; tests 1–4 |
| M-robustness | REDUCED | M 24→48 flat (42/44, 25/26); M ≥ 270 not measured |
| p-robustness (p=10 → 64) and k=0 | OPEN | k=0 needs 77–124 iterations; p not tested (box overloaded, load 22–31) |
| production within 30 GB | **OPEN / NOT MET** | M=603: none; M=270: marginal (27 GB, ~10–15 h per Newton step) |

**Feasibility verdict:** convergent structure found: overlapping annulus rings with all m, plus a small exact m-coarse solve.
- It is not feasible at doc80, M=603.
- It is marginal at doc80, M≈270, K≈28 on one 64-core pod, using the one-k-at-a-time factors.

**Minimal missing input:** a ring-block solver whose fill does not grow as p². Candidates:
- a p-multigrid inside each ring block, with the m-coupling kept in the smoother on all dofs;
- or a low-order (p≈8) radial surrogate of the ring blocks, if it still preconditions the p=64 operator. This is untested.

The previous finding that coupling only the low-order dofs stalls argues against the surrogate.

## Self-referee
- The operator is assembled at demo size as a stand-in for the matrix-free action. Iteration counts are algebraic
  and are unaffected by this. The production memory figures are models, not measurements.
- Each measurement uses one random right-hand side per k. Only k = 0 and 1 were measured; k ≥ 2 and p = 64 were not.
- The flop-rate conversions to hours assume about 5e11 flop/s on 64 cores. That is uncertain by 3×.

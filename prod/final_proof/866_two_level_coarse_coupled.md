# 866 — Killing the 21 GB: a two-level 𝒜 with a small k-coupled coarse space

## Mechanism
The slow directions of 𝒜J (864) are spatially coarse and low-k.
- Their harmonic energy (mean over the 8 slowest Ritz vectors) is k = 0: 0.24, k = 1: 0.55, k = 2: 0.11, k = 3: 0.07, and < 0.01 per k above that. So about **90% is at k ≤ 2**.
- They are captured by a much coarser reduced basis (coarsecap.py). Fraction of each slow Ritz vector lost under projection onto a coarse galred basis:

| coarse basis (M_in, n, m0) | N (all k) | slow-mode loss (median / max) |
|---|---|---|
| 48, 10, 4 | 79,757 | 0.05 / 0.33 |
| 48, 16, 8 | 99,047 | 0.04 / 0.33 |
| 96, 20, 8 | 154,130 | 0.01 / 0.04 |
| 24, 16, 8 | 74,351 | 0.06 / 0.33 |

The 0.33 is one pair (λ ≈ 0.096 ± 0.295i) with inner |m| > 48 content. The Re λ < 0 pair is captured to 0.00.

So the coupled inverse is needed only on a **coarse** space. Classic two-level:
  I − 𝒜J = (I − 𝒜_f J)(I − C J),  C = E J_c⁻¹ Eᵀ,
- J_c = Q_cᵀ J Q_c is the Galerkin projection of the **true k-coupled J** onto the coarse basis restricted to k ≤ 2.
- The phase row and the Ω column are included. The phase reference is now set (gc.set_phase_ref). Without it the phase row is identically 0 and J is exactly singular, which affected 860–864's runs: that floor was ≈ |b_last| and was not the cause of the stall. With the phase row on, 863's deflated 𝒜 on the true J gives 0.655 at 80 its.

## Construction (probeJc.py, twolev.py)
- Coarse basis: galred with M_in = 24, n = 16, m0 = 8, RED_ORTH_BLOCKS = 1, so every column belongs to one harmonic. k ≤ 2 gives **7,126 coarse dofs**, plus the Ω/phase border: 7,127.
- J_c by distance-2 radially coloured probing of R2.Jv (full k-coupled J): 19 colours × 50 = 950 probes, **≈ 20 min** on two processes. Dense LU: 7,127² × 8 B = **0.4 GB**. The coarse phase row comes from the k = 1 columns.
- Fine level: 863's deflated per-k exact-mean reduced PC, unchanged.
- Transfers: E = R.red ∘ R2.full and Eᵀ ≈ R2.red ∘ R.full.

## Result: GMRES on the TRUE (k-coupled, phase-bordered) near-field Jacobian, all k, random b

| 𝒜 | its | true relative residual |
|---|---|---|
| deflated per-k PC (863), phase row off | 80 | 0.73 |
| deflated per-k PC, phase row on | 80 | 0.655 |
| **two-level (coarse k ≤ 2 coupled, 7.1k dofs) + deflated per-k** | **60** | **0.147** |

So a 0.4 GB coarse solve replaces the 21 GB coupled factorisation and does most of its job. The whole 𝒜 runs in about 3.5 GB.

## Next levers, all cheap
1. Deflate the one poorly captured pair (λ ≈ 0.096 ± 0.295i, inner high m) exactly, from its Ritz vectors.
2. Raise the coarse space to k ≤ 3 (k = 3 holds 7% of the slow energy). That adds 2 × 2,850 dofs, so the dense LU is about 0.9 GB.
3. Repeat the 𝒜J Arnoldi to see what remains, then the polynomial (doc 861) on whatever spread is left, then Z₁.

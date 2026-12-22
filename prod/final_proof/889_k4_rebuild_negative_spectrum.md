# 889 — k ≤ 4 rebuilt; the ρ ≈ 1 modes are at λ ≈ −1, not +1, and damping fixes them

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

## Rebuild
The container was replaced and /tmp was lost, so every exact block was re-probed:
- A22/A12 with probe22p.py, rewritten from doc 858: 19 colours, 1508 probes per k.
- A11/A21f with probeA11k.py: about 3500 probes per k.
- Rows with rowT0, rowT12 and rowT34.

Probes are now resumable, and the blocks are mirrored to persistent storage.

Per-k check on the rebuilt PC:

| k | ‖(I − P J₀)u‖ |
|---|---|
| 0 | 8.4e-7 |
| 1 | 3.9e-6 |
| 2 | 6.2e-7 |
| 3 | 3.8e-7 |
| 4 | 4.4e-7 |

## Test: Gauss–Seidel sweep over the rest harmonics instead of block-Jacobi
The rest harmonics are k = 0, 2, 3, 4. The driver is cmd889/20_defs.py, with Srest and its exact transpose.
- **Ritz values of M (40 steps):** 1.666², 1.59, 1.435, 1.218², 1.18², 0.888². These are essentially unchanged.
- **Ritz values of E (30 steps):** the top pair has |λ| = 1.063, slightly worse than with Jacobi (1.02).

So the diagnosis in doc 888, that the rest-block Jacobi is the culprit, is **wrong**.

## Diagnosis from the Hessenberg eigenvectors (50_diag.py)
**Dominant Ritz values:** λ = −1.019 ± 0.301i, −0.924, −0.836 ± 0.367i, −0.664 ± 0.53i, and so on. They all lie in the left half-plane.

**Where the eigenvectors live:**
- They sit on k = 2, 3, 4.
- Per-harmonic H¹ norms are k2 0.51, k3 0.50, k4 0.29, k1 0.32 and k0 0.11.
- They carry no Ω component.

**Meaning:** λ(E) ≈ −1 means λ(P_b·DF) ≈ 2. The preconditioner over-corrects these modes by about a factor of 2. This is not a missing coupling; it is a scaling error, and plain relaxation removes it.

## Fix: damped Neumann iteration
Use E_ω = I − ω P_b DF = (1 − ω)I + ωE.
- **Ritz values:** the Krylov space is the same, so Ritz(E_ω) = 1 − ω + ω·Ritz(E) exactly.
- **Choice of ω:** minimising max |1 − ω(1 − μ)| over the 30 Ritz values gives ω = 0.73 and ρ(E_ω) ≈ **0.58**.
- **Earlier k ≤ 3 result:** the value ρ = 0.84 in doc 887 was probably the same left-half-plane cluster.

**Running next:** a power iteration for ‖E_ω¹⁶‖ (cmd889/60_Ew.py).

## Result: ‖E_ω¹⁶‖ at ω = 0.73, k ≤ 4, bordered, H¹ norm
Power iteration on (E_ω¹⁶)*E_ω¹⁶:

| iteration | estimate |
|---|---|
| 0 (random start) | 6.6e-6 |
| 1 | 3.395e-3 |
| 2 | **3.404e-3** (converged) |

So 𝒜 = ω Σ_{j<16} E_ωʲ P_b gives ‖I − 𝒜·DF‖ ≈ 3.4e-3 on the k ≤ 4 truncated problem.
For comparison, the undamped iteration had ρ ≈ 1.06.
This is still a floating-point estimate on the truncated harmonic set, not an enclosure. Harmonics k ≥ 5 are not yet in.

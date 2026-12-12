# 852 — The bad subspace of PJ is not k-coupling: it is the PC's m-truncation of the mean flow

This corrects the diagnosis of 839, 849 and 850.

## Where the bad Ritz vectors of I − PJ live (starn1, bm=1 PC)
Harmonic energy fractions of the top Ritz vectors:
- |λ| = 2.90: k = 4 (0.15), k = 5 (0.81).
- |λ| = 2.56: k = 5–7.
- |λ| = 2.28: k = 3–5.
- |λ| = 1.20: k = 7–9.

There is essentially nothing at k = 0–2. In angular modes they sit at |m| ≈ 10–80. So they are *not* the low-k Floquet/transient directions that 839 assumed.

## Split of the defect PJv − v (defsplit.py)
J₀ = J with the base reduced to its time mean c₀ (k-diagonal). "m-trunc" is ‖P J₀ v − v‖ and "k-coupling" is ‖P(J − J₀)v‖.

| |λ| | total | m-trunc (mean flow) | k-coupling |
|---|---|---|---|
| 2.90 | 2.90 | 2.59 | 0.57 |
| 2.56 | 2.56 | 2.04 | 0.68 |
| 2.28 | 2.28 | 1.77 | 0.77 |
| 1.94 | 1.94 | 1.51 | 0.61 |
| 1.20 | 1.20 | 1.05 | 0.23 |

## Which mean-flow m-content matters (defsplitm.py, top vector)
The base is c₀ truncated to |m| ≤ B:

| B | 1 | 2 | 4 | 8 | 16 | 40 | 176 |
|---|---|---|---|---|---|---|---|
| ‖P J(c₀,≤B) v − v‖ | 0.000 | 0.21 | 0.61 | 1.28 | 2.17 | 2.60 | 2.59 |

‖c₀‖ by |m| band: 0–1: 3.7, 2–3: 1.44, 4–7: 0.68, 8–15: 0.30, 16–39: 0.078, ≥40: 1.7e-3.

The B = 1 entry is 0 exactly, which confirms that the bm=1 PC is the exact inverse of the |Δm| ≤ 1 mean-flow operator. The defect comes from the mean-flow (wake) m-content out to |m| ≈ 16–40.

## Consequences
1. **The wall is not the harmonic coupling.** The time-domain programme of 850–851 (stepping plus a capacitance closure) attacks the smaller term. Lemma A stays true, but it isn't the binding issue.
2. **The binding issue** is per-k advection by the wake mean flow, which is wide-band in m. In spectral (m) form it is a convolution with c₀ (bandwidth about 40). A dense-band LU per k is 353 × 81 × 177² complex64 ≈ 7 GB, which does not fit.
3. **Natural fix: a physical-θ, low-order per-k preconditioner.** Advection by the mean flow is *local* in θ. Build each k-block D_k (exact time-mean operator, all m) as a sparse matrix in (θ_j, r) collocation with a low-order θ-stencil, and factor it with sparse LU (2D problem, 353 × 177 = 62k unknowns per k; nested-dissection fill is roughly 0.1–0.3 GB). Use it as a preconditioner for the exact spectral D_k (Orszag-type spectral equivalence).
   - The k-coupling defect (0.2–0.8 on these vectors) then remains, and outer GMRES has to absorb it.
   - The closure rows stay in m-space, as the m-local part plus a Woodbury correction, as in the current PC.
4. **Cheapest test before building:** a per-k GMRES on J₀ restricted to one k (spatial dimension 27k), preconditioned by the bm=1 block, gives the iteration count without any new factorisation. If that converges in tens of iterations, the nested 𝒜 = GMRES_k(J₀) as PC for outer GMRES(J) may already be enough. No new code is needed beyond restricting to one k.

## Addendum: the cheapest test (item 4) fails
GMRES on J₀ (time-mean base: k-diagonal, all m) with the bm=1 PC, random b (gm0mean.py):
- 40 its: relative residual 0.90 (137 s).
- 120 its (restart 120): 0.60 (418 s).

Compare full J: 0.90 after 200 its (848). So even with the harmonic coupling removed entirely, the wake mean-flow operator at |m| ≲ 40 is not solvable with the |Δm| ≤ 1 preconditioner. This confirms the split above.

The 𝒜 problem on this box is now a single, classical one: a good per-k preconditioner for Oseen advection by a wide-band (in m) mean flow.

Next: the physical-θ low-order sparse per-k factor (item 3). It needs the k-block D_k as an explicit operator in (θ, r), built from the same Stokes-pairing rows.

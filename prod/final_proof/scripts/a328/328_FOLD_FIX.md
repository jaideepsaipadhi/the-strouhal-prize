# 328 — Fold fix for the 325 street model: exact Hermite triples, OU check, arclength continuation

Inputs: 325 (+Referee v74), 319, 312. Everything is numpy float, so every number is **IND**. The couplings are **MODEL**, with one exception: the Hermite triples are now exact and arb-checked.

Files in `scripts/a328/`:
- `street328.py`: street325 with the changes in §1.
  - `TNORM=global` (default): physical, unrescaled triples. `TNORM=class` gives 325's per-class rescaling.
  - `CLOSE=drop`: top-mode sink.
  - Pseudo-arclength continuation.
- `run328.sh` and `run328b.sh` produce `f328_*`. `summary328.py` writes `summary328.log`.
- `arbcheck328.py`: arb check of the triples.
- `lin328.py`: ‖L⁻¹‖ diagnostic.

## 0. Verdict
| item | result |
|---|---|
| (0) **325's n-non-convergence at n_η = 1** | **Continuation artefact, not n.** 325's natural-parameter stepping jumped a turning point: at n 48 smin fell to 2.6e-5 at λ 0.5188, then rose to 5.4e-4 at 0.547. The arclength run gives a genuine turning point at **A₁\* = 0.2583 (n 48)**, against 0.260 / 0.259 at n 64 / 96 (319). The n_η = 1 fold of the 325 closure is therefore n-converged: 0.258–0.260 |
| (1) Exact triples | T_{m;ab} = −∫ψ_m′ψ_aψ_b with ψ_m′ from the exact ladder identity, by exact Gauss–Hermite. arb (`acb.integral`, 1140 triples, m,a,b ≤ 17): \|float − arb\| ≤ **2.0e-15**. T_{1;11} = 0 exactly (325 had 3.6e-6 from `np.gradient`) |
| "Ratios grow like √m" (325 §3, Referee pt 2) | **False.** max_{a,b}\|T_{m;ab}\| = 0.29, 0.61, 0.61, 0.60, … for m = 0, 2, 4, …: bounded. The physical structure is a nearest-neighbour ladder T_{m;m±1,0} ≈ ±0.6 |
| (2) Damping | **The code's OU rate is the true one.** In η = y/√(νx), with profile e^{−η²/4} and basis ψ_m(η/√2), ∂_x − ν∂_y² projects diagonally onto rate (m − m₀)/(2x). This is exact, not an under-estimate. No extra physical damping exists to add. The top-mode sink (`CLOSE=drop`) changes nothing: ‖J⁻¹‖ is 579.7/578/772.6/1689 vs 525/565/774/1693 for n_η 2/4/6/8, and there is no fold in either case |
| (3) Fold with physical triples (`global`) | **No fold.** Every run reaches A₁ ≥ 0.497: n_η 1–8 at n 48 and 64 (K_c 4), and n_η 1–8 at n 64 and 96 (K_c 2). With LMAX 4 there is still **no fold up to A₁ ≈ 2.0** (n_η 1, 2 at n 48 and 64). n_η 4–8 at LMAX 4 were still running at write-up |
| Fold with the 325 rescaling (`class`, exact T) | Reproduces 325 exactly: 0.258 / 0.231 / 0.221 / 0.208 / 0.186 / 0.175 / 0.161 / 0.154. So the drift belongs to the rescaling, not to triple accuracy |
| **What causes the fold** | **One sign.** At n_η = 1, `class` and `global` differ only in the even-k ← odd×odd coupling. Its exact Galerkin ratio is T_{1;00}/T_{0;01} = **−2**; 325's class rescaling forces **+1**. Tests (n 48, n_η 1): `signonly` (Galerkin sign, magnitude 1) gives **no fold**. `magonly` (325 sign, magnitude 2) gives a **fold at 0.193**. Keeping 312's (1;11) value (`global312`) is identical to `global`. The fold of the whole 312/319/325 family is set by the sign 312 assigns to second-harmonic generation |
| ‖J⁻¹‖_∞ at A₁ = 0.2228 (`global`) | n 48: 472, 525, 548, 565, 693, 774, 987, 1693 (n_η 1–8). n 64: 466, 508, 523, 572, 589, 794, 1018, 1738. K_c 2 at n 96: 475, 531, 552, 582, 1079, 1830 (n_η 1, 2, 3, 4, 6, 8). **Converged in n.** **Converged in n_η only up to n_η ≈ 4–5 (≈ 550–590)** |
| Growth of ‖J⁻¹‖ at n_η ≥ 6 | It is already present in the **linear** operator at λ = 0 (`lin328.py`: 445 / 466 / 500 / 771 / 1678 for n_η 1/2/4/6/8). It peaks at mid modes m ≈ 4–8 at s ≈ 3e4. It is **not NXI-converged**: at n_η 8, NXI 80/160/320 gives 1678/3023/1861, while n_η 4 gives 500/517/522. Cause: the 325 per-mode BS ξ-quadrature under-resolves h_m(√(2νx)ξ) at large x. This is a BS-quadrature defect, not the closure. The no-fold result is NXI-robust (n_η 6, NXI 320: no fold, ‖J⁻¹‖ 883) |

## 1. Changes (street328 vs street325)
- **Triples.**
  - The derivative uses the ladder identity: ψ_m′ = √(m/2)ψ_{m−1} − √((m+1)/2)ψ_{m+1}.
  - The integral I_{abc} = ∫ψ_aψ_bψ_c is computed by Gauss–Hermite with 3M+8 nodes after η = t√(2/3). This is exact for polynomial·e^{−3η²/2}.
- **TNORM=global.**
  - Rule: β^{m;ab}_{jl} = β_{jl}·T_{m;ab}/T_{0;01} for j, l, k ≠ 0, so the physical transport constant β_{jl}/T_{0;01} is one number with no per-class rescale.
  - Consequence: n_η = 1 no longer equals 312 in the even-k rows. That is the point of the change.
  - k = 0 rows and columns keep 325's rule, because the mean-flow scalar is not a Hermite profile.
  - κ₀ is calibrated as in 312.
- **CLOSE=drop.** The top retained η-mode gets no quadratic forcing.
- **Continuation.** Pseudo-arclength in (Y, λ), using Keller bordering (complex J LU, real λ). The fold is located where dλ/ds changes sign, refined by a 3-point quadratic. ‖J⁻¹‖ at λ = 0.2228/0.4975 comes from a Newton solve from the bracketing arc point on the same branch.

## 2. Table
See `summary328.log`. The `glob`, `class`, `drop`, `g312` and `L4` tags are as in §0.

## 3. Honest reading
1. **The referee's artefact diagnosis is confirmed, with a sharper mechanism.** Two things were wrong in 325:
   - The fold itself came from the per-class renormalisation. Specifically, the n_η = 1 calibration flips the sign of the even-harmonic generation coefficient relative to the exact Galerkin triple. There was no high-mode pumping: the triples are bounded and the OU damping is exact.
   - The "n-non-convergence" came from continuation jumping a branch.
2. **What is NOT settled.** The 312 β_{jl} are built from majorant constants (Cold/Cnew, cJ). They are magnitudes with a uniform sign convention, not signed physical coefficients. `global` takes the sign from the exact Hermite parity structure on top of β's sign for odd k. Both of these are consistent choices:
   - "312's sign is a modelling assumption"
   - "the Galerkin sign is physical given one transport constant"
   
   But **the existence of the fold flips with this one sign** (no fold vs fold at 0.19–0.26). The model cannot certify which sign is right. A signed calibration is needed: the phase and sign of the k = 2 response to k = 1 forcing, from DNS or from the 242 Hermite–FD march (283 §2.4 item 11).
3. **Under the physical-sign closure:**
   - A₁ = 0.2228 is a regular point. ‖J⁻¹‖_∞ ≈ 470–590 for n_η ≤ 5, and it is n-converged (48/64/96).
   - The branch continues without a fold to A₁ ≈ 2 at low n_η, so it also passes the target A₁ = 0.4975.
   - Caveat: ‖J⁻¹‖ at n_η ≥ 6 is not quadrature-converged (BS ξ-grid). Fix: an adaptive ξ-grid scaled by 1/√(νx), with ≥ m points per Hermite oscillation.
4. **Status.** A1 is still BLOCKED, but the blocker is now precise:
   - (i) the sign of second-harmonic generation (one number, checkable against DNS);
   - (ii) the BS ξ-quadrature at n_η ≥ 6.

   The fold of 319/325 is **not** a property of the flow at 0.2228 under exact Galerkin couplings.

## Batch results (f328_*.log, checked 2026-10-01 20:2x UTC)
All runs finished (no street328 process left).
- Exact (unrescaled) triples, K_c=2: n=64 and n=96, n_η = 1,2,3,4,6,8 — **no fold** up to λ≈1.00–1.05 (A₁ ≈ 0.50–0.52) in every case. ‖J‖₂ 1.20e3 (n64) / 2.71e3 (n96); nan for n_η ≥ 6 at n96 and n_η=8 at n64 (norm estimator, not the solve).
- K_c=4, n=48, n_η=1: exact/"g312" closures — no fold to A₁ 0.535; old rescaled "class" closure — FOLD at A₁* = 0.25831 (reproduces 319/325).
- ⇒ The 319/325 fold is confirmed as an artefact of the rescaled η-closure; with exact Galerkin triples the true A₁(300)=0.2228 is a regular point for all n_η ≤ 8 tested. Remaining caveat (unchanged): the even-harmonic generation sign (−2 exact vs +1 rescaled) must be confirmed against DNS / the 242 march. All float (IND).

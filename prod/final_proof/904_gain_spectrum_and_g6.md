# 904 — Nothing hides beyond the two slow modes; the budget with every known term; the orbit on the finer grid g6

Floating point throughout. Norm N: ℓ¹ over time harmonics, X_k for k ≠ 0, the new norm of 902 for k = 0.

## 1. Singular values of the inner inverse 𝒜 (`gkl.py`)
Golub–Kahan–Lanczos on 𝒜: L² → X with full reorthogonalisation, the slow mode U removed (grid g1, K = 13, frozen closure), 8 steps:

| | σ₁ | σ₂ | σ₃ | σ₄ | σ₅ | σ₆ | σ₇ |
|---|---|---|---|---|---|---|---|
| value | 5168 | 974.4 | 605.9 | 452.5 | 297.4 | 212 | 129 |
| Lanczos residual | – | 0.0 | 0.0 | 0.1 | 2.0 | 23 | 16 |
| harmonic of the forcing | 1 | 0 | 1 | 0 | 0 | 0 | 1 |
| forcing in r > 45 | 51 % | 96 % | 53 % | 96 % | 94 % | 93 % | 86 % |

- 897's value 971 for the second one is confirmed, and there is **no other large direction**. The first five are converged; six and seven are not.
- Modes 2, 4, 5, 6 are steady forcings in the last three radii, next to the cut. They look like an effect of the outflow rows at r = 48, not of the wake. Not checked on another cut radius.

## 2. The gain the proof needs
The unit ball of ℓ¹ over harmonics has single-harmonic forcings as extreme points. So the gain from ℓ¹ to N is the worst single-harmonic gain, and a forcing at ±k₀ with k₀ ≠ 0 has ℓ² size 1/√2. For 𝒜 without the slow mode (`gain2.py`):

| forcing in | largest N, resolved modes |
|---|---|
| k = 0 | 843 |
| k = ±1 | **978** |

I use **1100**, to leave room for the unresolved modes. 902 and 903 used 745 and 1380; the correct number lies between them.
The slow-mode functional is smaller than assumed: |⟨w, f⟩| ≤ 0.70‖f‖_{ℓ¹} (shares of w: 0.256 at k = 0, 0.966 at k = 1).

## 3. Budget with all known terms (`budget904.py`)
New compared with 902:
- δΩ·∂_th. At unit forcing U has δΩ = 37 and |δΩ∂_tU| = 2.5e5, which is 14 % of |Q(U)|. The values for the remaining modes and for h₀ are rough upper guesses (12, 2000; 0.01, 5).
- Leaks of the outer feedback T (903): other directions into U (0.12), among themselves (0.15), U into the others (0.5 after scaling). These extrapolate from the directions tested.

| slow gain × 0.73, second gain 1100 | largest allowed Y |
|---|---|
| quadratic terms only | 2.7e-4 |
| + δΩ·∂_t | 2.5e-4 |
| + feedback leaks | **1.9e-4** |

With second gain 978 / 1500 the last line is 2.0e-4 / 1.6e-4. **This replaces the 2.7e-4 / 2.1e-4 of 902–903.**

## 4. Orbit on g6
Grid `12,11,272,K,G8:2:44:1,Z8.0:96`, wake functions (18,80,1.2) and (18,104,1.2), K = 16, same boundary data as the g5 orbit. Ω = 0.383160401, ‖P F‖ = 3.1e-8.

| distance (ℓ¹ X) | |
|---|---|
| g4 → g5 (899, K = 10) | 2.34e-4 |
| g5 → g6 (K = 16) | **5.7e-5** |

- 903 gave 8.0e-5 with 6 harmonics. The difference is truncation at K = 6, so the K = 16 value is the one to use.
- The ratio of the two steps is about 4. If the next step gains the same factor, **g6's own error is about 1.9e-5** (extrapolated). Strictly, g5's error is then 7.6e-5, not 5.7e-5.

**Independent check** (`fine0.py`: residual on a finer space, order 12, |m| ≤ 304, K = 10): 2.7e-7 in total, against 8.7e-7 for g5 (899–900, K = 16). Of this, 2.6e-7 sits at k = 10, where the check itself cuts off the interaction with harmonics above 10. The harmonics k = 0 to 8 together give about 7e-8. So 1.9e-5 looks like a safe figure for g6's error, but it is not a direct measurement.

## 5. Matching on g6
One outer solve on the g6 orbit: mismatch 1.3e-6 in g_A (weighted), as an orbit change **1.4e-5** (ℓ¹).

## 6. Budget now
| | ℓ¹ |
|---|---|
| inner grid g6 (extrapolated) | 1.9e-5 |
| outer grid (903) | 0.8e-5 |
| matching | 1.4e-5 |
| **total Y** | **4.1e-5** |
| allowed (§3) | 1.9e-4 |

**Margin about 4.6** (3.8 with second gain 1500). For the g5 orbit the same count gives 9.1e-5 and a margin of 2.0, not the 2.8 / 2.2 of 903, because the allowed Y has come down.

## 7. Not covered
- Z₀ with Γ on g5 or g6, and 𝒜 itself measured on those grids. The spectrum above is from g1.
- The norm of T over all directions.
- The computed wake strip and its tail constants (901), and the ring problem with closure rows (903).
- Everything is floating point. No enclosure exists yet for any of these numbers.

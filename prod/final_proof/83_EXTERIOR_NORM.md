# 83 — Exterior harmonic norm: decision (item A0, round v22)

Inputs: 12 (X_ext/Y_ext, Theorem N, Lemma Q′, SV), 66, 78 (Ê, Schur zeros, E_x, A_t/A_g), 79 (Λ_R(k), C_TA(k) route (ii), lift, R4 mismatch), REFEREE "78–79".
Scripts: `scripts/extn_scan.py` (→ `extn_scan.log/json`, ~5 min), `scripts/extn_final.py` (→ `extn_final.log`, <1 min). Decision file: `scripts/extnorm_choice.json`.
All numbers FLOAT/INDICATIVE unless marked PROVED. ρ = 1 throughout (REFEREE 78–79 (ii)). Λ_P = 6.025 (REFEREE (iii)).

## 0. Decision

**SPLIT norm, s = α = 1, K_E = 290:**

  ‖v‖_X = Σ_{|k|<K_E} (1+|k|) N(v_k) + ( Σ_{|k|≥K_E} ((1+|k|) N(v_k))² )^{½},  N(v_k) = sup_{r>R₁} W|v_k|,

and Y_ext has the same harmonic weights on n(f_k). On |k| < K_E this is **12's X_ext exactly**, so it also matches the core n_v (BASIS_SPEC ℓ¹(1+|k|)). On |k| ≥ K_E it is a weighted ℓ², which matches Ê's ℓ²_k (78) and allows α = s = 1 instead of α > 3/2.

Why this one: the binding Z₀ cycles are c→t→e→c and c→g→e→c (78 §8.1 matrix). Both close through the **reverse edge c←e = z_ce·r_c**. Every candidate that changes the low range away from ℓ¹(1+|k|) pays r_c = 24–81 (weighted ℓ²) there. 12 unchanged pays α > 3/2, which gives A_g ≈ 1e5. SPLIT is the only family with Perron < 1 at ε = 1e-6 (table §3).

## 1. Candidates and edge constants (`extn_scan.log` [1]–[2], K = 290)

| family | C_alg | α required | r_c (e→core) | f_ec | C_TA | E_x (α req.) | Perron (ε=1e-6) |
|---|---|---|---|---|---|---|---|
| ℓ¹(1+\|k\|) (12) | 1 | > 3/2 (1.75) | 1 | 1 | 1.61e4 | 1.78e3 (A_g 9.9e4) | 2.29 |
| ℓ² (1+\|k\|)^¾ | 2.86 | ¾ | 81.2 | 1 | 260 | 5.01e3 | 1.89 |
| ℓ² (1+\|k\|)^1 | 2.14 | 1 | 24.1 | 1 | 1.04e3 | 5.29e3 | 2.03 |
| ℓ² s = 1.5 / 2 | 1.71 / 1.57 | 1.5 / 2 | 3.4 / 1.5 | 17 / 290 | 1.7e4 / 2.7e5 | — | 2.95 / 6.69 |
| ℓ^∞ s = 1.5 / 2 | 8.2 / 4.6 | — | 64 / 12 | — | — | — | 7.85 / 12.9 |
| hybrid ℓ¹ \|k\|≤5 / ℓ² beyond | 1.58 | 1 | 23.8 | 1 | 1.10e3 | 5.29e3 | 2.03 |
| **SPLIT s = 1 (ℓ¹ \|k\|<K_E / ℓ² beyond)** | **3/2 (PROVED)** | 1 | **1** | **1** | 1.61e4 | 5.29e3 | **0.916** |
| SPLIT s = ¾ (fallback) | 1.50 (num.) | ¾ | 1 | 1 | 1.61e4 | 2.07e4 | 0.831 |

Other edges under SPLIT (all PROVED as bookkeeping):
- **e→t:** ℓ¹(1+|k|) → unweighted ℓ²_k is a contraction, so the factor is 1 × the per-k constant.
- **e→g (Ê):** the per-k ratio k^α/(1+k)^s ≤ 1 at α = s. The factor is 1.
- **Lift:** the operator is k-diagonal, so its norm is sup_k = **127.8** (79, IND).
- **Λ_R(k):** a per-k quantity, unchanged (79 table). It enters only through C_TA and E_x.

## 2. Proofs

**Lemma 83-I (the inverse carries over) [PROVED].**
- Let Φ be any solid (monotone) homogeneous sequence norm. Put ‖v‖_X = Φ((N(v_k))_k) and ‖f‖_Y = Φ((n(f_k))_k).
- Theorem N (12 §6), together with 07 at k = 0, gives per harmonic N(u_k) ≤ M n(f_k), with M = max(C_flux, sup_k μ̄_k, 2.49e3) independent of k.
- Then ‖u‖_X = Φ(N(u_k)) ≤ Φ(M n(f_k)) = M‖f‖_Y.
- Surjectivity: each f_k has a preimage u_k, and the assembled u has finite X-norm by the same inequality.
- Lemma SV acts per k and is unchanged.
- SPLIT is solid, so ‖𝓛⁻¹‖ ≤ 3.82e3, the same as 12. The constants are still IND as in 12.

**Lemma 83-A (algebra) [PROVED, K_E ≥ 32].** Write w_k = 1+|k|, split a = a_L + a_H, and use two weight inequalities:
- (W2) w_k ≤ w_j w_{k−j};
- (W3) w_k ≤ w_j + w_{k−j}.

The four product pieces:
- **L∗L:** the Wiener bound gives ‖c‖_{ℓ¹(w)} ≤ ‖a_L‖‖b_L‖, and ℓ² ≤ ℓ¹ on the high slots. Coefficient **1**.
- **L∗H → high:** (W2) plus Young ℓ¹∗ℓ² → ℓ² gives coefficient **1**.
- **L∗H → low:**
  - For fixed j (|j| < K), the k with |k| < K ≤ |k−j| number at most |j|.
  - r = w_k/(w_j w_{k−j}) ≤ 1/w_j, because w_k ≤ w_{k−j}.
  - So Cauchy–Schwarz in k gives coefficient ≤ (|j|/(1+|j|)²)^{½} ≤ **½** (exact sup 0.4983 at K = 290).
- **H∗H → low:** |c_k| ≤ ‖a_H‖_{ℓ²}‖b_H‖_{ℓ²} ≤ ‖a_H‖‖b_H‖/(K+1)². Summing gives Σ_{|k|<K} w_k/(K+1)² = (K²+K−1)/(K+1)² < 1.
- **H∗H → high:** (W3) plus Young ℓ²∗ℓ¹ → ℓ², with ‖b_H‖_{ℓ¹} ≤ √(2/K)‖b_H‖. Coefficient ≤ 2√(2/K).
- **Totals:** L∗H ≤ 3/2 and H∗H ≤ 1 + 2√(2/K) ≤ 3/2 for K ≥ 32. Hence **C_alg ≤ 3/2**.

The brute-force estimator gives 1.5017 at K = 290. Its low-output bound is looser than the proof, so the proof governs. The harmonic constant multiplies 12's spatial coefficients (W submultiplicativity is pointwise in x).
- **Consequences:** Lemma Q′ coefficient 1 → 3/2, exterior Lip(DF) 3 → 4.5, and the x̄-coupling 2‖v̄‖ → 3‖v̄‖. Since x̄ has only low harmonics, only L∗L and L∗H are involved.

## 3. Z₀ (78 §8.1 unified 5×5, Perron = optimal-θ criterion; `extn_final.log` [C]–[D])

| K_E | C_TA | E_x (α=1) | A_t / A_g | Perron ε=1e-6 | Perron ε=3e-4 | ε* (Perron=1) |
|---|---|---|---|---|---|---|
| 130 | 6.76e3 | — | no Ê design (q ≤ 0.9 fails, 78) | n/a | n/a | — |
| 160 | 8.17e3 | 1.12e4 | 195 / 1201 (borrowed from K = 290) | 0.983 | 6.34 | 1.1e-6 |
| 200 | 1.05e4 | 7.39e3 | 195 / 1201 (borrowed) | 0.920 | 5.74 | 1.4e-6 |
| **290** | **1.61e4** | **5.29e3** | **195 / 1201** | **0.916** | 5.50 | **1.4e-6** |
| 340 | 1.90e4 | 4.63e3 | 138 / 729 | 0.824 | 4.64 | 2.2e-6 |

**Sensitivity to the placeholder z_ce (K = 290):**

| z_ce | 0.01 | 0.05 | 0.1 | 0.2 |
|---|---|---|---|---|
| Perron | 0.635 | 0.916 | 1.100 | 1.338 |

For comparison, ℓ²(s=1) gives 1.21 / 2.03 / 2.55 / 3.22 at the same z_ce values: it fails even at z_ce = 0.01.

**Continuity check:** 79's 4×4 toy matrix gives 1.586 / 0.971, which reproduces REFEREE's values.

## 4. Z₂ / Lip rows (79 §3.2 re-done)

The low range is 12's norm, so 79 R4's bookkeeping applies, with W_K = (Σ_{|l|<K}(1+|l|)²)^{½} = 4043 at K = 290:

| Lip row | SPLIT, K = 290 | ℓ²(s=1) |
|---|---|---|
| (J,t)+(c,t) | **6.0e5/θ_T** | 4.0e4 |
| (t,t) | **5.6e8/θ_T²** | 2.4e7 |

- **Cost:** SPLIT pays about 20× in the (t,t) row, and ℓ²(s=1) avoids this. That does not rescue ℓ², because ℓ² fails Z₀.
- **Rows 7 and T1:** × 3/2.
- **The 79 R4 value** (Z₂ = 3.2e9, K = 100) must be rerun at K = 290 with θ_g. The assembler update (64 plus θ_g) is not in my scope.

## 5. Status

| item | status | evidence |
|---|---|---|
| Norm decision | CLOSED (decision) | §0, extnorm_choice.json |
| 12 inverse under the new norm | CLOSED (PROVED structure; constants IND as in 12) | Lemma 83-I |
| Algebra constant 3/2 | CLOSED (PROVED, K_E ≥ 32) | Lemma 83-A, extn_final [A] |
| r_c = f_ec = 1, e→t, e→g, lift factors | CLOSED (bookkeeping) | §1 |
| C_TA, E_x, Perron per K_E | REDUCED (IND; K=160/200 borrow A's; K=130 no Ê) | §3 |
| Z₀ < 1 | REDUCED: Perron 0.916 **iff z_ce ≲ 0.07** and ε ≤ 1.4e-6 | §3 |
| Z₂ / target | OPEN: needs a θ_g-aware assembler with the §4 rows | §4 |

**Minimal missing inputs:**
- a derived z_ce (the core←exterior interface constant, 64 R8 placeholder), which must be ≲ 0.07;
- certified A_t, A_g at K_E = 290, α = 1;
- the Z₂ assembly.

## 6. Self-referee
- **Everything hinges on the placeholder z_ce = 0.05.** Every other exterior edge is now ≤ 1 by construction. If z_ce turns out to be k-diagonal with decay in k, weighted ℓ² would come back into play. That has not been checked.
- **C_TA is not reduced (1.6e4).** SPLIT tolerates it only because the reverse edge is 1. It still costs Z₂ via the (t,t) row.
- **Borrowed amplifications:** A_t and A_g at K = 160/200 are borrowed from K = 290 (78 has no Ê design there). Those Perron values are optimistic.
- **Fallback s = ¾:** it has the better Perron (0.831), but its algebra constant is numerical only, and c_∞ is 5× larger (2.42 vs 0.48), which feeds Z₂.
- **ε ≤ 1.4e-6:** this is tighter than 78's P2 (1e-6) by only a factor of 1.4.

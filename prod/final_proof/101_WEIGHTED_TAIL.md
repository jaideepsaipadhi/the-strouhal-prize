# 101 — Weighted time-tail norm: removes the ℓ²→ℓ¹(1+|k|) aggregation loss (item: exterior coupling C_TA)

## Change
Tail slot t (|k|<K_E) norm: ℓ²_k → ℓ²((1+|k|)) (same weight w_k=1+|k| as Ê and SPLIT's high range). Exterior, core, Ê unchanged.

## Lemma 101-1 (edge aggregation) [PROVED]
For a k-diagonal map with per-harmonic constant C(k), ‖diag C‖_{ℓ²(w)→ℓ¹(w)} = (Σ_{|k|<K_E} C(k)²)^{½} (Cauchy–Schwarz, sharp). Previously ‖·‖_{ℓ²→ℓ¹(w)} = (Σ(w_kC(k))²)^{½}.
Reverse edges ℓ¹(w)→ℓ²(w): ‖x‖_{ℓ²(w)} ≤ ‖x‖_{ℓ¹(w)}, factor 1 (no reverse mismatch, unlike 79's weighted-ℓ² exterior).

## Lemma 101-2 (products) [PROVED]
w is submultiplicative: w_k ≤ w_j w_{k−j}. Hence w_k|(a∗b)_k| ≤ (|wa|∗|wb|)_k, so
‖a∗b‖_{ℓ²(w)} ≤ ‖a‖_{ℓ¹(w)}‖b‖_{ℓ²(w)} (Young), sup_k w_k|(b∗b′)_k| ≤ ‖b‖_{ℓ²(w)}‖b′‖_{ℓ²(w)}.
Lip rows of 99 §3.2 therefore lose the factor w_k: S_R=(ΣΛ_R(k)²)^{½}, T_L=ΣΛ_R(k).

## Lemma 101-3 (tail inverse in the weighted norm) [PROVED modulo 59/85 bookkeeping]
Conjugate L by w: (wLw⁻¹ − L) acts only through convolution with x̄'s oscillating harmonics U_j (j≠0); the mean flow Ū (j=0) and all k-diagonal parts commute with w. By Lemma 101-2 the oscillating coupling constant C̃=Σ_{j≠0}sup|U_j| (85 Thm 1 form) is replaced by C̃_w=Σ_{j≠0}(1+|j|)sup|U_j| (same for G̃ with ∇U_j). 85 Thm 1's proof is per-harmonic energy + Young in k, so it goes through verbatim with C̃→C̃_w, G̃→G̃_w. 59's time-sup form does NOT transfer (ℓ²(w) is not a time-pointwise norm) — use 85's harmonic-sum form.
Cost: with shedding-dominated harmonics (j=1 dominant) C̃_w ≈ 2–2.3 C̃, so K_E rises: 85's table C̃ 0.25→0.5 gives K_E(½) 87→160.

## Numbers (scripts/kn0_rows.json per-k data, Λ=6.025, K_E=290; plug-ins v̄=0.25, G_A=0.15 as in 99)
| quantity | old (ℓ² tail) | new (ℓ²(w) tail) | gain |
|---|---|---|---|
| C_TA aggregate | 2.354e4 | 681 | ×35 |
| S_R ((J,t),(c,t) rows) | 1.39e5 | 3.69e3 | ×38 |
| T_L ((t,t) row) | 3.22e6 | 4.06e4 | ×79 |
Tail weight (1+|k|)^β, β>1: C_TA 511 (1.25), 406 (1.5) — saturates; remaining C_TA is dominated by |k|≤4 (C_TA(1)=353 from Λ_R(1)=1931, the low-frequency Oseen kernel).

## Status
| item | status | evidence |
|---|---|---|
| ℓ²→ℓ¹(w) aggregation loss (87 T5, ×390) | CLOSED (removed) | L101-1 |
| reverse mismatch | none (factor 1) | L101-1 |
| Lip rows | reduced ×38–79 (84 needed ÷100) | L101-2 |
| C_TA ≲ 100 (87 Perron) / ≲ 15 (84 target) | OPEN: 681 | low-k Oseen kernel |
| tail inverse in new norm | PROVED form; K_E rises ~×1.8 via C̃_w | L101-3 |

## Self-referee
- L101-1/2 are elementary and sharp. OK.
- L101-3: relies on 85 Thm 1 (model operator, no interface rows — REFEREE v22). Same caveat inherited. 59's bound is not usable in this norm.
- Tail defect is now measured in ℓ²(w): high-|k| residual components are weighted up to ×290; harmless if x̄ residual decays in k, but the defect targets (93) must be recomputed in this norm.
- 84/83's Perron and Z₂ must be rerun with C_TA=681 and the new Lip rows; not done here.
- Remaining C_TA is low-k; next lever is Λ_R(k) at k=1..4 (kernel constant) or z_ce(k) at low k.

# 357: ‖P⊥‖ in the lemma's norm. CERTIFIED (arb): π⊥ = 1.0000342 (+/- 5e-10). Item 354 §4.3 (the norm part) is CLOSED.

Script: `pperp357.py` (run from `scripts/`, ~2 s; it reuses 288's `fluxgap.py` objects verbatim) → `pperp357.log`.
Run: `OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=0.001,1.47 R0V=300 python3 a357/pperp357.py`

## 1. P⊥ exactly as used (288/293 flux split, cited in 354 H3)
- P⊥v = v − α(v)G′, with α(v) = f(v)/f(G′) and f(v) = ∫_ℝ η v.
- G′ is the flux mode, with L G′ = 0 and f(G′) = −2√π.
- The norm is X = L²_w restricted to odd functions, with the r8c hybrid weight. As in 288, it is computed on the half-line: the Gaussian core on [0, R], and the exact w beyond R.
- For odd v, f(v) = ⟨v, 2η/w⟩_{w,half}. So the dual mode is η/w, and P⊥ is a rank-one **oblique** projection along G′.

## 2. Closed form
For a nontrivial rank-one projection, ‖I − P‖ = ‖P‖. This gives

  ‖P⊥‖ = ‖G′‖_w · ‖2η/w‖_w / |f(G′)| = ‖G′‖_w √psn / √π = 1/cos∠(G′, η/w),

with psn = ∫₀^∞ η²/w (288's quantity).
- **Pure Gaussian weight:** G′ = −(η/2)/w is parallel to η/w, so ‖P⊥‖ = 1 exactly (P⊥ is orthogonal).
- **Hybrid weight:** the deviation comes only from the weight beyond R.

## 3. Numbers (arb, 120-bit, R₀ 300, D 1.47)
- psn = 3.545179188 (Gaussian value 2√π = 3.544908)
- ‖G′‖_w = 0.9413924445 (Gaussian value 0.9413924)
- **π⊥ = [1.000034234 ± 4.9e-10]**

## 4. Z₁ update (354 table, with π⊥ inserted)
- G = 1.00567 → **1.00571**.
- In the loop window:

| P | Z₁ (K1 n480) | Z₁ (K3 n320) |
|---|---|---|
| 1 | **0.0851** | 0.0869 |
| 2 | 0.0922 | 0.0940 |
| 3 | 0.0991 | 0.1010 |

- Budget is 0.1327. The change from π⊥ is at most 1e-5 in Z₁.
- G and Z₁ themselves remain IND, because C_sg, μ and Ξ (354 §4.1, 4.2, 4.4) are still open. Only π⊥ is certified here.
- Still open from H3: parity of the actual coupling rows (symbolic).

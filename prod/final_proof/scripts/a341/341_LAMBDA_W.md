# 341: H -> r8c-w transfer of Λ by cutting the WEIGHT. Certified (arb): Λ̄_w(0) ≤ 3.6140, e₀Λ̄_w ≤ 0.2087, w-gap g_c ≥ 0.76832. Chain closes (loop 0.889)

Script `a341/lam341.py [d]` (arb, prec 128; env KX341 x-cells, HE341 η-step). Run: `KX341=200 HE341=0.005 python3 lam341.py 3.1` (501 s) -> `lam341_3.1.{log,json}`.
Chain: in `a330/`, `LJ336=../a341/lam341_3.1.json OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 ROWSB=full python3 chain336.py ../a327/trace_R300_ledger.json 29.9 4:0.4949,6:0.6395,8:0.2206,10:0.02878,12:0.00126` -> `a341/chain341_lam341.log`.

## 1. The argument (units Q_w = 1, k odd, ∫ηk = 0, w = Lk)
**Ground-state form.** With v = w e^{μ} (ρ_w = e^{2μ}), Q_w(w) = ∫v′² + U_w v², U_w = η²/16 − 3/4 on |η| ≤ 7 and λ₀ = c − 3/4 = 0.98 beyond. The junction terms s(7)ρ(7)w(7)² from ∫w′²ρ_w and from T_s cancel exactly. Under the isometry U f = f e^{μ−η²/8} : L²_w → L²_H, the image has the same v, and Q_H(Uf) = ∫v′² + (η²/16 − 3/4)v².

**Weight cut.** χ = cos θ, χ = 1 on |η| ≤ 7, θ linear 0 → π/2 on [7, 7+d], d = 3.1. Set w₁ = U(χw) + βG′, with β fixing the flux. Q_H(w₁) = Q_H(Uχw), since LG′ = 0. The flat IMS identity (χv)′² + (ζv)′² = v′² + θ′²v² gives
  Q_H(w₁) ≤ Q_w + ∫K v², with K = θ′² + χ²(η²/16 − 3/4) − λ₀ on |η| > 7 and K = 0 on the core.
- K₊ = 1.88153 (arb). So Q_H(w₁) ≤ (1 + K₊/g) Q_w = 2.9379 Q_w.
- The bound K ≥ 49/16 − c = 1.3325 is unavoidable for any cut that keeps χ = 1 on the core. The optimal ODE profile gives 1.77, against 1.88 for the linear profile.
- Nothing is cut inside |η| ≤ 7, where the coefficients are O(1). That was the failure in 340.

**k-split.** k₁ = L_H⁻¹w₁ (Hermite n ≥ 3) and k₂ = k − k₁. On |η| ≤ 7, Lk₂ = −βG′, so k₂ = κG′ + βp exactly, with p = ½η e^{−z}S(z), z = η²/4, S = Σ_{k≥1} z^k/(k(3/2)_k). Here Lp = −G′, which is the λ-derivative of the Kummer family ηe^{−z}M(−λ, 3/2, z). κ comes from ∫ηk₂ = 0:
  |κ| ≤ (|β||∫ηp| + ‖k‖_w√J₇ + ‖k₁‖_H√J_H7)/|∫_{−7}^{7}ηG′|
  |β| ≤ W√J₇/(2√π), with J₇ = ∫_{|η|>7}η²/ρ_w ≤ 8.37e−4.
  This gives β ≤ 8.3e−3 and κ ≤ 3.66e−2.

**Identity.** With F(k, w) = L(Pk)·w:
  B^w(k) = B^H(k₁) − ∫_{>7}F(k₁, w₁)ρ_H + ∫_{≤7}[κL(PG′) + βL(Pp)]wρ − β∫_{≤7}L(Pk₁)G′ρ + ∫_{>7}F(k, w)ρ_w.
Hence
  Λ_w ≤ Λ̄_H(1 + K₊/g) + E_out + E_H7 + E_core.
- E_out and E_H7 use the coefficient sups over |η| > 7, which are small. They use L(ck) = cw + (c″ + ηc′/2)k + 2c′k′ and L(bk′) = bw′ + 2b′w + qk′ − 2b′k.
- E_core uses N_G = ‖L(PG′)‖_{H,≤7} and N_p = ‖L(Pp)‖_{H,≤7}, computed as arb cell integrals.
- Norms: ‖w‖ ≤ g^{−1/2}, ‖w′‖² ≤ 1 + 1/g, ‖k‖ ≤ ‖w‖/g and ‖k′‖² ≤ ‖w‖‖k‖ + ‖k‖² (all in w). On the H side, ‖w₁‖ ≤ W + β‖G′‖_H, ‖k₁‖ ≤ ‖w₁‖ and ‖k₁′‖² ≤ 2‖w₁‖².
- The x-uniformity is handled with 200 x-cells and the sup over s′ ≥ s.

## 2. Results (arb)
| s ≥ | Λ̄_H (337) | main ×2.938 | E_out | E_H7 | E_core | **Λ̄_w** | e₀Λ̄_w |
|---|---|---|---|---|---|---|---|
| 0 | 0.28024 | 0.8233 | 0.9599 | 0.9818 | 0.8490 | **3.6140** | **0.2087** |
| 0.0953 | 0.22649 | 0.6654 | 0.6794 | 0.6945 | 0.5684 | 2.6078 | 0.1506 |
| 0.5 | 0.09866 | 0.2899 | 0.1626 | 0.1659 | 0.1246 | 0.7429 | 0.0429 |
| 1 | 0.02877 | 0.0845 | 0.0299 | 0.0305 | 0.0254 | 0.1703 | 0.0098 |

**w-gap.** g_c ≥ g(1 − e₀Λ̄_w) = **0.76832**. The H value 0.98382 is unchanged.

Λ̄_w is 12.9 times Λ̄_H. Most of that is the error terms, about 2.8 of the 3.6. In order of size:
- the q k′ row (sup q over |η| > 7 ≈ 0.29 at x = 1);
- κN_G (N_G ≈ 10 at x = 1);
- βN_p (N_p ≈ 34).

## 3. Chain (chain336, route B, full rows, x₁ = 300)
| Λ used | e₀Λ(0) | a₃(τ₀) | **loop (N3)** | thr ·K_tr | Z1_max |
|---|---|---|---|---|---|
| Λ̄_H (337, untransferred) | 0.0162 | 0.523 | 0.702 | 0.7053 | 0.160 |
| **Λ̄_w (341)** | **0.2087** | **0.715** | **0.889** | **0.7522** | **0.1327** |

The second LOOP line, the argmax-window variant, is 1.070. Under 337 it was 0.760. It is a diagnostic variant as in 336/337, but it now exceeds 1, so it should be checked that it is indeed non-decisive.

## 4. Status
| item | status |
|---|---|
| H → w transfer of Λ (weight cut, explicit tails) | **CERTIFIED (arb)**, on POD inputs (x_v, modes), and with g = 0.9709 taken from r8c |
| Λ̄_w(0) ≤ 3.614; w-gap ≥ 0.768 | certified |
| Item-4 chain | loop 0.889 < 1 (planning float on arb inputs); margin is 11%, down from 30% |
| Tightening (not done) | ODE-optimal θ (K₊ 1.77); per-η weighted integrals instead of sups for E_out/E_H7 (q k′ dominates); joint κG′ + βp bound |

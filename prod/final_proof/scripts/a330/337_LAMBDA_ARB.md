# 337: route-B constant Λ certified in arb in the H weight, uniformly in s ≥ 0. Λ̄(0) ≤ 0.28024, so e₀Λ̄ ≤ 0.01618. The H→w transfer is NOT done

Scripts (`a330/`):
- `lambda337.py [NTOP] [KCELLS]` (arb, python-flint, prec 256). Production run: `python3 lambda337.py 61 200`, 338 s. Output: `lambda337_61.{log,json}`.
- Chain: `LJ336=lambda337_61.json OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 ROWSB=full python3 chain336.py ../a327/trace_R300_ledger.json 29.9 4:0.4949,6:0.6395,8:0.2206,10:0.02878,12:0.00126`. This command reproduces 336's B_0_full exactly when `LJ336` is left at its default. Output: `chain337_lambda337_{61,x2,x4,x8}.log`, where the x2, x4 and x8 runs multiply Λ̄ by 2, 4 and 8 as transfer allowances.

## 1. What is certified
The setting is the H weight e^{η²/4} on the odd flux-free class, with basis φ_n = G⁽ⁿ⁾/‖G⁽ⁿ⁾‖, n odd ≥ 3.
- Lφ_n = −λ_nφ_n with λ_n = (n−1)/2.
- B_i(k,k) = ⟨L(P_i k), Lk⟩_H and Q = Σλ³k².
- B₂ (c′k) is 0 by parity.

**Coefficients, exact in Hermite form.**
- The heat semigroup gives h_{1+ξ} = Σ_j ξ^j/j!·G⁽²ʲ⁾. With x = e^{−s}:
  - c = Σ_{m even ≤ 12} γ_m(x)G⁽ᵐ⁾ + r₆
  - b = −ξ₀xA_eff·h′ − Σ(n/2)A_eff a_n x^{n/2}G⁽ⁿ⁻¹⁾ = Σ_{m odd ≤ 13} δ_m(x)G⁽ᵐ⁾ + r_b
- The remainders r₆ and r_b come from the Taylor remainder with sup|G⁽ᵐ⁾| ≤ Γ((m+1)/2)/√π. They are booked as crude rows: ≤ 1.4e-6 and ≤ 7.3e-7.
- The float check reproduces c to 4e-8.

**Galerkin block.** The modes are n ≤ 61 (30 modes). Entries are exact Gaussian moments (∫p·e^{−aη²}, rational p). The certified max |eig| comes from float eig followed by arb LDL positive-definiteness of μ̄I ± S.

**Tail, explicit.** Split z = u (n ≤ 61) + v (n > 61), with λ* = 31. Then
  |B| ≤ μQ_u + α√(Q_uQ_v) + τQ_v, which is bounded by the top eigenvalue of [[μ, α/2], [α/2, τ]].
- α is built from exact Gram matrices of Π_>L(Pu) and Π_>P*L²u. These are ‖f‖² − Σ_{p ≤ 61, p = 1 included}⟨f, φ_p⟩², computed as exact moments with a = 3/4 and 1/2.
- τ comes from the identities
  - L(cv) = cw − Σ(m+1)/2·γ_mG⁽ᵐ⁾·v + 2c′v′
  - L(bv′) = bw′ + 2b′w + (b″ − b/2 − ηb′/2)v′ − 2b′v, with ⟨bw′, w⟩ = −½⟨(b′ + ηb/2)w, w⟩
- together with the mode bounds ‖w‖² ≤ Q/λ*, ‖v‖ ≤ ‖w‖/λ* and ‖v′‖ ≤ √(λ*+1)/λ*·‖w‖.
- The sups are η-cell enclosures (h = 0.01 on [0, 20]) plus an explicit e^{−100} tail.

**Uniform in s.** There are 200 cells in x ∈ [0, 1]. On each cell, the expansion γ(x) = γ(x_c) + (x−x_c)γ′(x_c) + ½(x−x_c)²γ″ is used, with |γ″_m| ≤ its value at x = 1 (the coefficients are one-signed).
- Weyl's inequality is applied to μ with Frobenius norms.
- α and τ are seminorms in γ, so the same expansion applies to them.
- Λ̄(s) is the sup over all s′ ≥ s.

## 2. Results (NTOP 61)
| s | Λ̄ (sup s′ ≥ s) | e₀Λ̄ | float 336 Λ |
|---|---|---|---|
| 0 | **0.28024** | **0.01618** | 0.2682 |
| 0.0953 | 0.22649 | 0.01308 | 0.2165 |
| 0.5 | 0.09866 | 0.00570 | — |
| 1 | 0.02877 | 0.00166 | 0.0268 |

Split at s = 0:
- c k: μ 0.0858, α 0.0071, τ 0.0197, giving 0.0860.
- b k′: μ 0.1843, α 0.0560, τ 0.1151, giving 0.1942.

The centre Galerkin μ values (0.0849 and 0.1818) agree with 336's r8c float values (0.0854 and 0.1829) to 0.6%.

**Gap of L_c.** Q_c ≥ (1 − e₀Λ̄)Q. In H this gives a gap ≥ 0.98382. Combined with the certified r8c g = 0.9709, it gives g_c ≥ **0.95519**, but only once the transfer below is supplied.

## 3. Chain (chain336, planning float on arb inputs, x₁ = 300, full rows)
| Λ used | e₀Λ(0) | a₃ | **loop** | thr ·K_tr | Z1_max |
|---|---|---|---|---|---|
| 336 float | 0.0155 | 0.522 | 0.702 | 0.7053 | 0.160 |
| **Λ̄ (337, H)** | **0.0162** | **0.523** | **0.702** | **0.7053** | **0.160** |
| 2Λ̄ | 0.0324 | 0.539 | 0.711 | 0.7061 | 0.160 |
| 4Λ̄ | 0.0647 | 0.571 | 0.732 | 0.7069 | 0.159 |
| 8Λ̄ | 0.1294 | 0.636 | 0.782 | 0.7145 | 0.155 |

The second LOOP line in the logs (0.760 / 0.773 / 0.810 / 0.899) is the argmax-window variant, the same as in 336's log.

## 4. Status (honest)
| item | status |
|---|---|
| Λ̄_H(s), uniform in s ≥ s_k, including the explicit Hermite tail and the h-expansion remainder | **CERTIFIED (arb)** in the H weight, on POD inputs (x_v, modes) |
| H → r8c-w transfer | **NOT DONE.** 314's `transfer314` bounds L²_w operator norms using a sharp cutoff ψ1_{[0,R]} + βG′. Λ is a ratio relative to Q, and the sharp cutoff has infinite Q_H, so that template does not apply. A smooth cutoff of w gives Q_H(χw) ≤ Q_w + (1 + sup\|χχ″ + ηχχ′/2\|)‖w‖² + \|T_tail\|. That is about a 3–4× factor plus localisation errors; it has not been written out or certified. The chain tolerates even 8Λ̄ (loop 0.78, a₃ 0.64) |
| Gap of L_c | ≥ 0.98382 in H; ≥ 0.95519 in w, conditional on the transfer |
| Chain | planning float, as in 334–336 |

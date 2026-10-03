# 338: the κ-fold term of route B, absorbed as an explicit-profile pairing (FLOAT Galerkin, planning level; NOT certified)

## Scripts (`a330/`)
- **`kfold338.py [NH] [NB]`** writes `kfold338_NH_NB.json` and `.log`.
  - It reuses the setup of routeb336 by exec: the same basis, r8c weight, grid and profile c(s), with x_v 29.9 and the 330 modes.
  - It computes K(s) = sup_k |⟨L(m w), w⟩_w^sym| / Q(w), where m = e c/(1 − e c), w = Lk and e = e₀e^{−s/2}.
  - K(s) is the full value at e(s), not a value per unit e, because m is nonlinear in e.
- **`chain336.py`** has a new option, `KF338=<json>`. When the option is unset, the behaviour is unchanged, and the 336 numbers reproduce exactly (`C336_check.log`).
  - With the option set, the κ-fold term NK on the full rows is replaced by KFMULT·K̃(s) + NK_rem.
  - K̃ = max(K_Gal, sup|m|) when KFMODE=msup (the default), or K̃ = K_Gal when KFMODE=gal.
  - NK_rem is the remainder-row linearisation of m(c+δ) − m(c), charged as e·δ/q² with q³ on the derivative rows, where q comes from the full rows.
- Logs: `KF_{1.25_msup,2_msup,1_gal}.log`.

## 1. Parity
- c is even and w is odd, so m w is odd.
- Unlike the c′k term of 336, the κ-fold pairing therefore does **not** vanish by parity. The gain comes only from replacing a product of sup-rows with the actual pairing.

## 2. K(0) per basis size (h 0.01, |η| ≤ 150)
| (NH, NB) | (20,24) | (28,32) | (28,48, h/2) | (40,48) | (56,48) |
|---|---|---|---|---|---|
| K(0) | 0.00767 | 0.00810 | 0.00810 | 0.00843 | 0.00865 |

- K(0) is **not converged in NH.** It grows slowly and is consistent with tending to sup|m| = e₀ sup|c|/(1 − e₀ sup c) = 0.00906: high Hermite modes localise where |m| is largest.
- Off-basis adversarial test (bumps, sin·Gauss, 200 random mixes): the maximum is 0.00729, which is below K(0).
  - One artefact was excluded. A sign(η)·bump that straddles 0 is discontinuous and not in D(L). Its finite-difference value of 0.00906 is spurious.
- **Planning charge:** 1.25·max(K_Gal, sup|m|)(s) = **0.0113** at s = 0. On the full rows the charge was **0.0570**, so it drops by a factor of 5.

## 3. Chain rerun (x₁ = 300, ROWSB full, RF 0.01)
| variant | Δa₃(τ₀) | a₃(τ₀) | loop (N3) | loop (θ_S) | Z2 | thr·K_tr | Z1_max |
|---|---|---|---|---|---|---|---|
| 336 (NK on full rows) | 0.0868 | 0.5219 | 0.7016 | 0.7598 | 1817.3 | 0.7053 | 0.1602 |
| **338: 1.25·max(K, sup m)** | **0.0428** | **0.4779** | **0.6828** | 0.7344 | 1810.6 | **0.7027** | **0.1618** |
| 338: 2·max (sensitivity) | 0.0496 | 0.4847 | 0.6855 | 0.7381 | 1811.6 | 0.7030 | 0.1615 |
| 338: bare Galerkin K | 0.0401 | 0.4752 | 0.6818 | 0.7329 | 1810.2 | 0.7025 | 0.1618 |

What this means:
- Δa₃ is halved.
- The loop improves by only 0.02 and Z1_max by 0.002, because the loop and the threshold are dominated by level-1/2 rows and θ_S, not by a₃.

## 4. Status
- **κ-fold term:** absorbed at the FLOAT-Galerkin level, with the same class of caveat as Λ in 336. A Galerkin max is a lower bound of the sup, and here the sup is not converged in NH. It is plausibly ≤ sup|m|, but that is **not proved**.
- **Proof route:** the natural rigorous route is direct. Write L(mw) = m Lw + 2m′w′ + (m″ + η m′/2)w. Then |⟨m Lw, w⟩| is bounded by sup|m|·Q plus commutator terms in m′ and m″, with explicit Hermite-Gaussian m. **Not done.**
- **Debt:** arb certification of both Λ (336) and K (338) remains open.

# 336: route (B). Absorbing c(τ, η) into the level-3 operator closes item 4 at R0 = 300 with no shift, at FLOAT-Galerkin planning level

Scripts (`a330/`):
- `routeb336.py [NH] [NB]` does a float Galerkin of the c-pairing in the r8c weight and writes `routeb336_NH_NB.json`.
- `chain336.py`, which is `item4_334.py` with one change: the level-3 M rows are replaced by e·Λ(s) + remainder rows.
- Logs: `B_{0,0.09531}_{full,rem}.log`.

Env:
- `ROWSB=full|rem` sets the level-1/2 ROWS.
- `RF336` is the c_tr remainder fraction (default 0.01, 10× the band residual 0.0010).
- `LJ336` is the Λ table.

## 1. What is computed
**The pairing.** Level 3 uses w = Lk. The c-terms in the linearisation are
  B_i(k) = ⟨L(e P_i k), w⟩_w, with P ∈ {c k, c′ k, b k′}.
This is 335 Part B's convention, i.e. the N3 rows of rows314.

**Route B.** Instead of bounding B_i by sup-norm rows, take
  Λ(s) = Σ_i sup_k |B_i^sym(k, k)| / Q(w)   (per unit e).
The base is c(s) = A_eff(h_{1+ξ} − G) + Σ a_n A_eff e^{−ns/2}G⁽ⁿ⁾ (x_v 29.9 and the five 330 modes), together with b = ∫₀c_τ.

**The level-3 coefficient** becomes
  Δa₃^B(p) = p·Λ(s) + p·lin(remainder rows) + NK(full rows).
- The remainder rows are c_dat + 0.01·c_tr.
- The κ-fold term NK is not absorbed and is kept on the full rows, which is conservative.
- Equivalently, g_c = g(1 − a₃^B).

**Galerkin setup.**
- Basis: odd, flux-free Hermite functions G⁽³⁾…G⁽⁵⁷⁾, plus 32–48 tail bumps out to |η| = 120 in the r8c tail weight.
- Grid: |η| ≤ 150 (also run to 250), with h = 0.01 (also run at 0.005).
- The basis is orthonormalised in Q.

## 2. Results (float)
| s | c k | c′ k | b k′ | Λ | **e₀Λ** | rows Δa₃ (334) |
|---|---|---|---|---|---|---|
| 0 | 0.0854 | **0 (parity)** | 0.1829 | 0.2682 | **0.0155** | 0.340 |
| 0.0953 | 0.0702 | 0 | 0.1463 | 0.2165 | 0.0125 | 0.282 |
| 1 | 0.0063 | 0 | 0.0205 | 0.0268 | 0.0015 | — |

- **Convergence.** Λ(0) is 0.26747 / 0.26824 / 0.26824 / 0.26825 for (NH, NB) = (12, 16) / (20, 24) / (28, 32) / (28, 48, h/2), and it is unchanged at |η| ≤ 250. The numeric gap is inf Q/‖w‖² = 0.981, against the certified g of 0.9709.
- **Parity.** c is even and k is odd, so c′k is even and its pairing with the odd w vanishes identically. The F1 row (1.45 of 4.90 per unit e) is pure overcharge.
- **The c-perturbed gap g_c.** At e₀ with unit signs, g_c equals g_num to 5 digits. **The absorbed operator has essentially the OU gap.**
- **Adversarial check.** 278 test functions outside the basis were tried: narrow core bumps at η 0.5–14 with widths 0.4/1/2.5, sin(kη)e^{−η²/σ}, and 200 random Hermite mixes. The worst Σ|B_i|/Q is 0.0504 [bump 2.75/2.5], which is below Λ = 0.268. 335's test maximum (0.00212/e₀ = 0.037) is also below Λ. No violations.

## 3. Chain rerun (chain336; planning float on arb inputs; L_I/W of 335 not needed at x₁ = 300)
| x₁ | level-1/2 ROWS | Δa₃(τ₁) | a₃(τ₁) | **loop (N3)** | b0_A | Z2 | thr ·K_tr | Z1_max |
|---|---|---|---|---|---|---|---|---|
| **300** | full (honest) | 0.0868 | **0.522** | **0.702** | 47.6 | 1817 | 0.705 | **0.160** |
| 300 | rem* | 0.0868 | 0.522 | 0.694 | 43.0 | 1777 | 0.690 | 0.169 |
| 330 | full | 0.0706 | 0.506 | 0.693 | 46.1 | 1803 | 0.700 | 0.164 |
| 330 | rem* | 0.0706 | 0.506 | 0.688 | 42.7 | 1775 | 0.689 | 0.170 |

\* "rem" also drops c from the level-1/2 Da/c₁, which would need a level-2 Galerkin that has **not** been done. Use the "full" rows.

The 330 rows exclude 335's interval factor W. They are not needed, because x₁ = 300 closes.

For comparison, routes A and C:
- Route A was loop 1.019 FAIL, a₃ 0.775.
- Route C at 330 was loop 0.984 with Z1 0.077.
- Route B at 300 gives a loop margin of 30% instead of 1.6%.

Of route B's Δa₃ = 0.087:
- 0.057 is the unabsorbed κ-fold NK on the full rows, now the largest piece;
- 0.0155 is the Galerkin term;
- 0.014 is the remainder.

## 4. Status (honest)
| item | status |
|---|---|
| Λ(s) | **FLOAT Galerkin. NOT certified.** A Galerkin max is a lower bound of the sup. Certification needs the 307/314 arb machinery: an exact-Gaussian Hermite block for c = poly·e^{−bη²} (h_{1+ξ} has b = 1/(4(1+ξ)), not a Fraction multiple of ¼, so it needs a new kernel family or ξ-interval enclosure); the explicit tail bound; and the H→w transfer. **NOT done.** Even a certified Λ ≤ 10× the float value (0.155 at e₀) keeps a₃ < 0.67 |
| Convergence and adversarial checks | basis- and grid-converged to 4 digits, with 278 off-basis tests below Λ. The checks are float only |
| Linearisation form | 335/rows314 convention P ∈ {ck, c′k, bk′} with Σ\|·\| (sign-agnostic). κ-fold not absorbed |
| Inputs | x_v/modes are POD; c_dat is IND; the remainder fraction RF = 0.01 is an assumption (10× the band residual, sup vs L²_w not proved) |
| Chain | planning float on arb inputs, as in 334/335 |
| **item 4** | **closes at planning level at x₁ = 300 (no shift)**: loop 0.70, a₃ 0.52, Z1_max 0.16. **Open:** arb certification of Λ (the main debt), and the level-2 analogue (only needed for "rem") |

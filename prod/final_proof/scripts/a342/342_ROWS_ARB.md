# 342: arb certification of the closed-form data rows (route B). Result: the c_tr rows are certified and the chain still closes. RF = 0.01 is NOT justified at the first bin (s < 0.05); it is replaced by a certified bound for s >= 0.05.

## Scripts
- `a342/rows342.py OUT.json` (arb, prec 64). The env variables are in the docstring.
  - Run: `DT342=0.01 HE342=0.02 python3 rows342.py rows342_d01_h02.json` (300 s).
  - Convergence check: `DT342=0.005 HE342=0.01` -> `rows342_d005_h01.json`. It agrees to 0.5%, e.g. F0 0.1618 vs 0.1616 and F3 0.6501 vs 0.6438.
- `a330/chain336.py` gains an option (the backup is `chain336.py.bak342`):
  - `CERT342=<rows342 json>` switches on the certified rows.
  - `RES342=rf|band` chooses how the remainder rows are built.
- Logs: `a342/chain342_*.log`.

## 1. What is certified (arb)
c_tr = A[h_{1+ξ} − G] + Σ A a_n x^{n/2} G^(n), with ξ = (x_v/R0)x and x = e^{−τ}.

**Every row.** All rows chain336 uses are certified as upper bounds of sup_{τ≥s, |η|≤14}:
- F0–F3, F0t, F1t, B0;
- the tails Tc0–2, Tb, Tft (7 ≤ |η| ≤ 14);
- the Gaussian rows f0 = |AG + c_tr|, f1, f1t, Tf1, f0t, Tf0t.

The theta_S denominators f0 and f0t get certified LOWER sups instead.

**Enclosure method.** The domain is cut into (τ, η) cells, with a second-order Taylor enclosure on each cell: point value, plus point gradient, plus an interval Hessian.
- All derivatives are exact term lists. They use ∂_ξ h^(p) = h^(p+2) (the heat equation) and ∂_x x^{n/2}.
- The Taylor form is required. The individual modes are of size about 3 (for example A a_8 sup|G^(8)| = 3.4), but they cancel to c of about 0.17. Naive ball evaluation gives F0 of 1.5.
- The last cell is x ∈ [0, e^{−4}], so the sup really runs over all τ ≥ s, including beyond the data window.

**Input balls.**
| input | value | radius | source |
|---|---|---|---|
| x_v | 29.9 | ±0.05 | half-ulp of the printed value |
| a_n | as given | half-ulp of the printed digits | — |
| A_eff = D/√(4πν) | — | relative 1e-9 | — |

Why half-ulp balls are the right widths: the fit error of the model (x_v, a_n) against the true trace is by definition the band residual r0, and that is handled in §3. Independent percent-level balls on the a_n are meaningless, because the modes are strongly correlated. For example, ±2% balls give F0 ≥ 1.5, which is vacuous.

**Rows at s = 0: arb versus float c_tr (0.01 grid).**
| row | arb | float |
|---|---|---|
| F0 | 0.1618 | 0.1583 |
| F1 | 0.2375 | 0.2318 |
| F2 | 0.3820 | 0.3632 |
| F3 | 0.6501 | 0.6212 |
| F0t | 0.3010 | 0.2841 |
| B0 | 0.2421 | 0.2386 |
| Tft | 0.3794 | 0.3775 |

## 2. The combined rows
A row is formed as arb sup|c_tr| + sup|c_dat| (triangle). Here c_dat is the IND street march, and its sup stays FLOAT. The triangle is only slightly looser than the old max over relative sign of |c_tr ± c_dat|, because c_dat is small.

## 3. RF = 0.01: the band-residual contribution
**The residual.** r0 is the residual of the τ0 trace against the model. Its size is ||r0||_{L²(e^{η²/8})} ≤ ε ||AG||_w, where ε = rel_band (the POD input).

**The smoothing bound.** r evolves exactly under the Oseen flow, so
  r(τ,η) = e^{τ/2}(4πT)^{−1/2} ∫ e^{−(ηe^{τ/2}−y)²/(4T)} r0(y) dy,  with T = e^τ − 1.
Cauchy–Schwarz in L²_w gives explicit bounds. For derivatives k ≥ 1 it uses Cramér's bound |He_k| e^{−v²/4} ≤ 1.0865 √(k!).
- |∂^k r| ≤ ε||AG||_w e^{τ/2}(4πT)^{−1/2} (e^{τ/2}/√(2T))^k C_k (8πT/(2+T))^{1/4} e^{−a²/(8(T+2))}, with a = ηe^{τ/2}.
- k = 0 has its own sharper form.
- Every factor decreases in τ, so the value at τ = s is the sup.
- The c_τ, b and tail rows follow from c_τ = c'' + ηc'/2 + c/2 and b = c'(η) − c'(0) + ηc/2.

**What it gives (ε = 0.001).**
| s | F0 | F2 | F0t | Tft |
|---|---|---|---|---|
| 0.05 | 3.6e-3 | 6.7e-2 | 8.2e-2 | 0.16 |
| 0.25 | 2.6e-3 | 1.0e-2 | 1.6e-2 | 3.2e-2 |
| 1.0 | 2.2e-3 | 3.0e-3 | 5.8e-3 | 1.0e-2 |

**Verdict on RF.**
- At s = 0 the bound is infinite. An L²_w residual does not control sup|r0|, let alone r0''. RF = 0.01 at τ0 is therefore unprovable from rel_band.
- For s ≥ 0.05, RF·c_tr (for example 0.0016 on F0 and 0.0038 on F2 at s = 0.05) is SMALLER than the certified bound. So RF = 0.01 was optimistic there.
- `RES342=band` uses the certified bound for s ≥ 0.05 and keeps RF·c_tr only in the s = 0 bin, which is flagged as FLOAT.

## 4. Chain (x1 = R0 = 300; Λ = lambda337_61, NK on full rows, as in 340)
| run | a3(τ0) | loop (N3) | thr K_tr | Z1_max |
|---|---|---|---|---|
| 340 float rows | 0.5226 | 0.7020 | 0.70532 | 0.16017 |
| 342 cert rows, RES rf (RF 0.01 everywhere) | 0.5259 | 0.7041 | 0.72897 | 0.14621 |
| **342 cert rows, RES band (ε 0.001; RF 0.01 only at s=0)** | **0.5259** | **0.7075** | **0.73005** | **0.14557** |
| the same, with RF 0.1 at s=0 | 0.5511 | 0.7197 | 0.72969 | 0.14578 |
| the same, with RF 1.0 at s=0 | 0.8040 | 1.0962 FAIL | 0.92463 | 0.0384 |

**Clean-radius check (r = 280: x_v 37.2, family only, no modes).** Rows were certified in `rows342_r280_xv37.2.json`, with c_tr F0 0.125 and F2 0.177.
- **RES rf with RF 1.08 (= 10 × 0.108):** a3 0.6189, loop 0.7666 (the theta_S loop is 0.9095), thr 0.71675, Z1_max 0.15339.
  - CAVEAT: Λ is the 29.9 + modes table, which is not recomputed for this c.
- **RES band with ε = 0.108:** the band rows are about 0.25–1.9 at s = 0.5–1, and the chain gives **CHAIN FAIL (a3 ≥ 1)**.
- Reading: a family-only fit with rel_band 0.108 cannot be certified through this smoothing bound. Only the five-mode fit (ε = 0.001) closes.

## 5. What remains float
1. **sup|c_dat|** on every row (IND street model, CN march).
2. **The s = 0 remainder bin.** RF·c_tr stays, because an L²_w band residual gives no sup control at τ0. The chain tolerates RF up to about 0.1 there, and fails at RF 1. Closing this needs a pointwise or H³-type residual measure at τ0 (POD side), or an N3-norm (L²-type) remainder pairing instead of sup rows.
3. **The POD inputs.**
   - x_v and a_n enter only as printed values; their fit quality is ε.
   - ε = 0.001 is itself a float least-squares number.
   - The rel_tail (Lemma T, beyond η_c) is still not carried.
4. **Λ (float Galerkin, H weight, not transferred).** This is the main debt, as in 336/340.
5. **κ-fold NK.** It is on the full rows and is now fed the certified rows, so it is fine as far as the rows go.
6. **Chain arithmetic.** Planning float, as in 304/314.

Item 4 is still NOT certified. The closed-form rows no longer contribute float error.

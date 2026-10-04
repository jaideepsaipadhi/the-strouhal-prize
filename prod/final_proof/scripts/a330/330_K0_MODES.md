# 330: the k0 residual carried as exact Oseen modes (answers the 327 Referee v74, owed items i–iii)

Changed scripts (in `scripts/a327/`): `trace327_k0.py` (POD; adds the residual diagnostics and the mode projection) and `ext327.py` (carries the modes in c_tr, adds `--modes`, `--no-modes` and `--sens`).
Outputs: `a330/sens330_xv6.41_mod.{log,json}`.

## 0. Verdict
| item | result | status |
|---|---|---|
| (1) rel diagnostics | trace327_k0 now reports, at ETA 8/10/12 (and the CLI ETA): rel (weighted e^{η²/8}), rel_unw, the dual-projection coefficients a_n/A for n ≤ NMAX = 12, the per-mode share relw_n, and **rel_trunc**, which is the part *not* captured by the modes. All of it goes into `k0` (primary ETA) and `k0.by_eta` | **plumbing tested** (synthetic). The orbit numbers are **POD** |
| (2) modes in c_tr | Exact law (§1): c_n = a_n e^{−nτ/2} G^{(n)}(η), with all rows in closed form. ext327 reads `k0.modes_rel` automatically and warns if rel_trunc > 0.05 | **CLOSED (algebra)**. Synthetic round-trip is exact |
| (3) sensitivity | At x_v = 6.41: **a₃ grows by 3.7–7.3 per unit relw_n** (n = 4…12), and the loop is strongly nonlinear. **Tolerance: the total relw of the carried modes must be ≲ 0.05** for the loop (≲ 0.07 for a₃ alone) | **planning** |
| Referee proxy “higher modes are cheaper” | **False for these rows.** Per unit weighted norm, mode n costs *more* than the virtual-origin shift, because F2/F3/F1t/F0t see G^{(n+2,n+3)} and the n/2 decay rate. Only the τ-sup at τ = 0 matters, and decay does not help there | — |
| rel = 0.50 | If it is real (rel_trunc small, stable across ETA/unweighted), **level 3 FAILS under every mode distribution.** It can only pass if 0.50 turns out to be a window/noise artefact (large rel_trunc, or rel_unw ≪ rel_w, or strong ETA dependence) | **OPEN (POD)** |

## 1. The exact Oseen modes
In similarity variables (τ = ln(x/R₀), η = y/√(νx)), the k = 0 exterior equation is f_τ = L₀f with L₀ = ∂² + (η/2)∂ + ½.
- G = e^{−η²/4} satisfies L₀G = 0.
- Commutator: ∂L₀ = L₀∂ + ½∂, so L₀G^{(n)} = −(n/2)G^{(n)}, where G^{(n)} = ∂ⁿG = (−1)ⁿ2^{−n/2}Heₙ(η/√2)G.
- So c_n(τ,η) = a_n e^{−nτ/2} G^{(n)}(η) is an **exact** solution. In physical variables the velocity deficit is a_n R₀^{n/2} x^{−(n+1)/2} G^{(n)}(y/√(νx)), which is the x^{−(n+1)/2} law.
- Dual functionals: a_n[r] = (−1)ⁿ2^{n/2}/(2√π n!) ∫ r Heₙ(η/√2) dη. This is biorthogonal because ∫Heₘ(η/√2)Heₙ(η/√2)e^{−η²/4} = 2√π n! δ_{mn}.
- Each moment evolves exactly, so the expansion of the residual r = f_e − A h_{1+ξ} is propagated exactly, with no truncation in τ.
- Cross-check: the virtual-origin family itself is h_{1+ξ} − G = Σ_{k≥1} ξ^k G^{(2k)}/k!, i.e. the coherent even-mode combination with decay e^{−kτ}.
- n = 0 and n = 2 vanish by the (flux, second-moment) fit; n = 1 and all odd n vanish by Kármán symmetry (the projection uses f_e).

**Rows** (added to c_tr in `trace_part`):
- c = Σ a e^{−nτ/2}G^{(n)}, and c1, c2, c3 use G^{(n+1,n+2,n+3)};
- c_τ = −(n/2)c and c1_τ = −(n/2)c1;
- b = ∫₀^η c_τ = −(n/2)a e^{−nτ/2}[G^{(n−1)}(η) − G^{(n−1)}(0)].

For even n, b(∞) = 0, so the zero-flux condition for Tb holds. Odd n breaks it (Tb 3.6 at a₃/A = 0.18), which is one more reason the Kármán check must be round-off.

## 2. Plumbing tests (local)
| test | result |
|---|---|
| synthetic f = A h_{1+6.41/300} + A(0.05G⁽⁴⁾ − 0.02G⁽⁶⁾) | recovered a₄/A = 0.0500, a₆/A = −0.0200, x_v 6.41, at ETA 10/12 to 1e-7 (ETA 8: 0.0501, window cut). rel_w 0.068, rel_trunc 4e-4 |
| synthetic white noise 0.02·A·e^{−η²/8} | rel_trunc ≈ rel (0.017). Modes ≈ 0. **A noise/window artefact shows up as rel_trunc ≈ rel** |
| ext327 with no modes | reproduces 327 (x_v 50: a₃ 0.6316, loop 0.7956) |
| ext327 on the synthetic JSON | picks up `k0.modes_rel`: a₃ 0.472 → 0.727, loop 0.677 → 0.950 (rel_w 0.068) |

## 3. Sensitivity (x_v 6.41, mod street, ledger trace; baseline a₃ 0.4719, loop 0.6774)
Coefficients are set so that relw_n = ‖a_nG^{(n)}‖_w/‖G‖_w equals ρ. The table takes the worst over ± signs.

| n | da₃/d relw | da₃/d(a_n/A) | loop at ρ = 0.02 | loop at ρ = 0.10 | relw at loop = 1 (lin. from 0.02) |
|---|---|---|---|---|---|
| 4 | 3.73 | 2.7 | 0.721 | 1.38 FAIL | 0.15 (0.046 from ρ = 0.1) |
| 6 | 4.69 | 8.4 | 0.735 | 3.38 FAIL | 0.11 |
| 8 | 5.55 | 34 | 0.749 | FAIL (a₃ ≥ 1) | 0.09 |
| 10 | 6.35 | 177 | 0.761 | FAIL | 0.08 |
| 12 | 7.13 | 1.1e3 | 0.775 | FAIL | 0.07 |
| (3, odd) | 5.07 | 2.8 | 0.740 | FAIL | 0.10 |

How to read the table:
- a₃ is close to linear: a₃ ≈ 0.472 + Σ s_n relw_n, with s_n ≈ 3.7 + 0.43(n − 4).
- The loop is convex in ρ. It is the binding test, and it is safe only for **Σ relw_n ≲ 0.05**.
- Compare the virtual-origin proxy: 327's x_v-scan gives Δa₃ ≈ 1.8–2.1 per unit of the referee's distance (x_v 50: 0.16/0.077; x_v 300: 0.65/0.366). So higher modes are 1.8–4× more expensive per unit norm, not cheaper.

## 4. Pod command
```
cd /workspace && tar xzf xv74.tgz && cd cyl/prod/final_proof/scripts/a327
TR=../a242/trace242_R300_orbit_23_14_128_8.json; ORB=/workspace/R300_orbit_23_14_128_8.npz
export OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300
GAL_R=300 python3 trace327_k0.py $ORB $TR 8 12 | tee ../a330/k0_330.log
python3 ext327.py $TR --json ../a330/rows330_R300.json | tee ../a330/ext330_R300.log          # modes from k0 automatically
python3 ext327.py $TR --no-modes --json ../a330/rows330_R300_nomodes.json > ../a330/ext330_R300_nomodes.log
```
Read `k0_330.log` as follows:
- If rel_w, rel_unw and the coefficients are stable across ETA 8/10/12 and rel_trunc ≪ rel, the residual is real and the chain (ext330 log) is decisive. With rel 0.5 it will FAIL.
- If rel_trunc ≈ rel, or the values move with ETA, the 0.50 is an artefact, and the carried modes give the honest rows.

## 5. Status
| item | status |
|---|---|
| Referee (i) | script done; numbers **POD** |
| Referee (ii) | **CLOSED** (exact modes, closed-form rows) |
| Referee (iii) | runs automatically in ext327 once k0 has modes; **POD** |
| item 4 | still OPEN. The new condition is x_v ≲ 89 **and** Σ_n relw_n ≲ 0.05 (loop), with rel_trunc ≲ 0.05 |

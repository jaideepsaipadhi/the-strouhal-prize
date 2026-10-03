# 345: the binding loop is the N3 loop (0.888), not the "argmax-window" 1.070. Λ̄_w tightened 3.614 → 3.535 (arb). The s = 0 band residual has no valid bound from the fit alone; the chain tolerates RF ≤ 0.20 there. At r = 280, Λ̄_w = 0.315.

## Scripts and logs (`a345/`)
- `lam345.py` is lam341 plus three options, set by env:
  - ODE-optimal cut θ, the default (`THETA345=ode`, `KSTAR345=1.79`);
  - the joint κG′ + βp core bound (`JOINT345=1`);
  - inputs `XV345` / `MODES345` / `LJH345` (the H table) / `OUT345`.
- `lambda345.py` is lambda337 with `XV345` / `MODES345` / `OUT345L`.
- Runs:
  - r300: `KX341=200 HE341=0.005 python3 lam345.py` → `lam345.json`, `lam345_r300.log` (213 s).
  - r280: `XV345=37.2 MODES345= OUT345L=lambda345_r280.json python3 lambda345.py 61` (82 s), then `XV345=37.2 MODES345= LJH345=lambda345_r280.json OUT345=lam345_r280.json python3 lam345.py` (69 s).
  - Chains, from `a330/` as in 341/342 with `LJ336=../a345/lam345*.json`: `chain345_r300_*.log` and `chain345_r280_summary.log`.

## 1. Which loop the proof requires
The "1.070" is **not** an argmax-window variant. Both LOOP lines in `chain341_lam341.log` have argmax τ−τ₀ = 0.50. They come from the two `run_chain` calls in `a314/rows314.py::assemble`:

| run | data unit | kernels | what it is | used for |
|---|---|---|---|---|
| (i) `TH=1`, `MU3/MV3`, entrainment θ_u/θ_v | N₃(S) | N₃ | loop gain N₃ → N₃, i.e. the 270 §1.4 sup over windows in the level-3 data norm | **the loop (binding)** |
| (ii) `TH=θ_S`(5.41) with L² μ and θ = 1 | ‖S‖_w | L² | readouts n₀/n₁/LkJ/m₂, b0_A, Z2_def, which feed the threshold | readouts and threshold only |

The code comment on run (ii) says: "its LOOP line is the L²→L² gain, not used". 314 §4 says: "the loop gain N₃ → N₃ is run with TH = 1 and the N₃ kernels; the readouts and Z2 separately, with TH = θ_S".

Why only (i) matters. The level-3 inequality (304) is an ODE for X² with source N₃(S). The fixed-point map closes in N₃ if the map (data in N₃) → (feedback data in N₃) is a contraction, and that is run (i). Run (ii) counts the same feedback as L²_w → (×θ_S) → N₃ → L² readouts → L²_w data. That is a contraction statement in a different norm, and it adds a θ_S ≈ 5.4 conversion on the data side; the proof never iterates in that norm. **Binding: run (i).**

Caveat. Run (i) uses THD = θ_D = 1.63, which is still an **OPEN input** (314 §4, the ‖∂_ηD‖/‖D‖ kernel). Run (ii) does not use THD. So the binding loop is conditional on THD.

## 2. Tightening Λ̄_w (arb)
| piece (s ≥ 0, x = 1 cell) | 341 | 345 | change |
|---|---|---|---|
| K₊ (cut) | 1.8815 (linear θ, d 3.1) | **1.8119** (ODE profile θ′ = √(K*+λ₀−cos²θ·V), K* 1.79, 197 linear pieces, d 1.97; certified per piece) | factor 2.938 → **2.866** |
| main = Λ̄_H × factor | 0.8233 | 0.8032 | — |
| E_out | 0.9599 | 0.9599 | — |
| E_H7 | 0.9818 | 0.9812 | — |
| E_core | 0.8490 | **0.7911** (joint form, min with 341 form) | κG′+βp = β(p + αG′) + ρG′, with α = −∫ηp/∫ηG′ = 2.944 and \|ρ\| ≤ (‖k‖√J₇ + ‖k₁‖√J_H7)/\|∫ηG′\| = 0.014; N_{p̃} 56.9 vs N_p 33.9 + 2.94 N_G 10.0 |
| **Λ̄_w(0)** | 3.6140 | **3.5354** | e₀Λ̄_w 0.2041; w-gap ≥ **0.7727** |

**Why E_out and E_H7 do not move.** Each is (sup of a coefficient over \|η\| > 7) × (global norms). The q·k′ row dominates, with sup q = 0.29 at η ≈ 7 and x = 1. That size is real: the even modes 8–12, fitted on \|η\| ≤ 5, have Hermite growth at η ≈ 7.
- Shrinking these terms needs a tail-localised norm ‖k‖_{w,>7}.
- Q_w gives no such norm, because the core form can be negative and K₊ > λ₀ blocks the IMS route.
- Not done. The per-η weighted variant does not help without such a localised norm.
- At r = 280, family only, the same terms are 0.001 (§4).

## 3. Band residual at τ₀ (s = 0)
**There is no valid bound from the fit.** At s = 0, rows need sup\|∂^k r₀\| for k ≤ 3 on \|η\| ≤ 14. The fit (x_v, a_n, ε) fixes r₀ only through ‖r₀‖_{L²_w} ≤ ε‖AG‖_w, which allows arbitrarily large pointwise derivatives. The pairing cannot be moved off r either: integrating by parts puts w″ or Lw on the test side, and Q(w) does not control them. The heat kernel is not the problem; the information is missing.

**Smoothing from r = 280 does not help.** The r = 280 trace is used as a stand-in for the r = 300 trace (rows342 keeps R₀ = 300). It is not propagated by Oseen over [280, 300], which lies inside the NS region. So it gives no free Δτ.

**The valid route (POD side).** r₀ = f_ring − model is an explicit analytic function: the orbit Fourier sum × radial basis, read through `trace327_k0.f_ring`. sup\|∂^k r₀\| can be certified by the rows342 cell/Taylor method on the orbit coefficients. That needs the M = 270 orbit npz. The local `/tmp/claude-0/sd/*.npz` are M = 24 and UNRESOLVED (314 §5).

**Acceptance test.** With Λ̄_w(345), certified rows and RES band, the binding loop as a function of RF at s = 0 is:

| RF | 0.01 | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 |
|---|---|---|---|---|---|---|
| loop (N3) | 0.888 | 0.935 | 0.965 | 0.998 | 1.034 | 1.075 |

So sup\|∂^k r₀\| ≤ **0.19** × (certified c_tr row) is required for k = 0..3 and for the τ/b/tail rows (at s = 0: F0 ≤ 0.031, F2 ≤ 0.073, F3 ≤ 0.12).

## 4. Results
r300 uses x_v 29.9 plus five modes and Λ̄_w(345). r280 uses x_v 37.2, family only, and Λ̄_w recomputed for this c.

| inputs | rows | Λ̄_w(0) | a₃(τ₀) | **loop N3 (binding)** | L²-loop (unused) | thr ·K_tr | Z1_max |
|---|---|---|---|---|---|---|---|
| r300, 341 config (float rows, RF 0.01) | float | 3.535 | 0.711 | **0.881** | 1.058 | 0.7491 | 0.1345 |
| **r300, cert rows, RES band, RF 0.01 at s = 0** | arb + c_dat | 3.535 | **0.714** | **0.888** | 1.261 | **0.7904** | **0.1110** |
| r300, the same with RF 0.1 at s = 0 | — | — | 0.739 | 0.935 | 1.352 | 0.8165 | 0.0964 |
| r280, cert rows, RES rf, RF 1.08 (ledger c_dat, the 342 convention) | arb + c_dat | **0.3147** (H 0.0982; out/H7 0.001, core 0.031) | **0.621** | **0.769** | 0.914 | **0.7171** | **0.1532** |
| r280, the same with the trace343_r280 c_dat | — | — | 0.611 | 0.760 | 0.744 | 0.6920 | 0.1682 |
| r280, RES band ε 0.108 | — | — | 0.500 at τ₀ | CHAIN FAIL (a₃ ≥ 1 for s > 0; band rows 0.25–1.9) | — | — | — |

The r280 "with modes, rel_band_w 0.0008" case is **not computed**: the r = 280 mode coefficients are not in this container. For it, run rows342, lambda345 and lam345 with `MODES345=` set to those coefficients.

## 5. Status
- **Binding loop:** N3 run (i), 0.888 at r300 with arb Λ̄_w and cert rows. It is conditional on THD (OPEN) and on RF at s = 0 being at most 0.19 (POD).
- **Λ̄_w ≤ 3.535 (arb).** The remaining slack is E_out + E_H7 ≈ 1.94, which needs a tail-localised norm.
- **r280 family only:** Λ̄_w is small (0.315), but the residual (rel_band 0.108) cannot be certified either at s = 0 or by band smoothing. Only a mode fit (ε ≈ 1e-3) can close.
- **Still float:** sup\|c_dat\|, the chain arithmetic, and the POD inputs.

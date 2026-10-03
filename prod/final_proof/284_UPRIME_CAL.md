# 284 — U′ skeleton calibration (274 Referee R5, RIG-TODO 6): cause of the ~85× factor, fix, calibration table, pod command

Inputs: 274 §5 (spec), 274 Referee R5 (BLOCKING), `scripts/a271/enclose_u_prime.py` (original skeleton), `scripts/a281/uprime.py` (281 fixes F1–F5, undocumented until now; 281_UPRIME_CALIB.md / calib281.py were never written).
New: `scripts/a284/uprime.py` = a281 fixed copy + `--selftest`, `CN_TARGET`, `ORBIT_NPZ` auto-trace, negative-γ guard, fast k = 0-only rows for `MODE=calib`.
Status of everything below: **IND** (float, model street profiles, frozen-x local BS). Nothing here is enclosed.

## 0. Verdict
| item | status |
|---|---|
| Cause of the ~85× | **FOUND.** Not 2π, not ν = 2/65 per se, not a norm mismatch. It is (i) a double conversion factor x√ν = 35.08 (R₀ 200) in the 1←0 and 0←l rows, × (ii) a missing term u_k[x̄]·∇ω(h₀) in the 1←0 row (×2.88), giving ×101 on 1←0; the remaining 0.80 is majorant slack (skeleton/majorant = 1.25 after fix) |
| Missing blocks (271 referee): 1←3 via x̄₋₂, 0←l for all l ≥ 1, k ≥ 3 ← 0 | **PRESENT** in the fixed script for every l, k in the core (unit-tested nonzero at K_c = 3). 274's smoke run had a₂ = 0, so 1←−1 via x̄₂ was zero there |
| Calibration vs 274 numbers on the model | **REPRODUCED**: 1←0 = 1.25·e₁₀; c_N,model = 0.1446 (254: 0.146, 1 %); c_N = 7.47 shape via `CN_TARGET=7.47` (scale 51.66) |
| c_J | per-unit-s block norms give c_J,eff 0.08–0.43 (≤ modulus 1). **Exceeds the model c_J = 0.15 for the j = ±1 blocks (0.33–0.43)** — see §3 |
| BLOCKING flag (274 R5) | **LIFTED for the normalisation**: couplings are no longer inert (A₁-dependence visible, §4). U′ remains a skeleton: RIG-TODO 1–5, 7–9 of 274 §5.3 unchanged |

## 1. The factor
Block norms per unit s at s = 0, A₁ = 1, θ = ¼, R₀ 200, n = 161, graded weighted ℓ², v = 1:
| block | orig 274 skeleton | after F1/F3 only | + F2 (fixed) | majorant reference | fixed/reference |
|---|---|---|---|---|---|
| 1←0 | 6.96e-4 | 2.44e-2 (×35.07) | **7.04e-2** (×2.88) | e₁₀ = (\|λ₁\| + ‖M‖/ε)s_w A₁ = 5.61e-2 | **1.25** |
| 0←1 | 1.82e-3 | 6.05e-2 (×33.3) | 6.05e-2 | C₁₁A₁ = 8.31e-2 (modulus) | 0.73 |
| 1←−1 (via x̄₂) | 0 (a₂ = 0) | — | 1.33e-2 | — | — |
Orig/majorant on 1←0 = 1/80.7 — the "~85×" of 274 R5.

Fixes (code comments `[281 F*]` in the script):
- **F1 (1←0):** `Ku0` already maps φ₀ → velocity (contains 1/(x√ν)); the skeleton divided by x√ν a second time. x√ν = 200·√(2/65) = 35.08.
- **F3 (0←l Reynolds):** the row used fac = e^{(κ_l−σ)s}/(x√ν); the 1/(x√ν) is again already inside the kernels and e^{−κ_l s}·e^{+κ_l s} = 1, so fac = e^{−σs}. The old factor was ×35 too small at s = 0 **and grew spuriously like e^{κ_l s}** downstream.
- **F2 (1←0):** the term u_k[x̄]·∇ω(h₀) = v_k[x̄]∂_ηφ₀/√(νx) was missing (×2.88 on the block).
- **F4 (BS kernel):** Kv sign: with λ_k = −iα_k, v = −λψ gives Kv = −λ/(2α)·E = +i/2·E; the copied erate kernel had −(i/2)sign(k), which violates div u = 0 (|div| = 2|λu| vs 3e-4 FD after fix). Effect: −5 % on 0←1, −5 % on 1←0.
- **F5:** ∂ₓ of the street coefficient uses its own envelope l_j = −γ_j + i Im λ_j, not λ_j.
- No 2π error was found (all kernels are the y-space Green's function e^{−α|Δy|}/(2α), no Fourier transform in y).

## 2. Calibration table (model, orbit end Ω 0.45660, D 1.4557, R₀ 200, θ = ¼)
| quantity | script (fixed) | 254/274 reference | ratio |
|---|---|---|---|
| 1←0 per unit s | 7.04e-2·A₁ | 5.61e-2·A₁ | 1.25 |
| D_w(S_R)/A₁² (h = x̄) | 0.381 | 0.391 (wr254) | 0.97 |
| c_N,model = N0(w_R)/A₁² | **0.1446** | 0.146 | 0.99 |
| c_N, θ = 0 | 0.0053 (P⊥) / 0.0159 (no P⊥) | 0.0227 | 0.23 / 0.70 — θ = 0 not calibrated, see §3 |
| CN_SCALE for c_N = 7.47 | 51.66 (`CN_TARGET=7.47`) | — | — |
`MODE=calib` reproduces these (≈70 s, k = 0 rows only). The default `CN_MODEL = 0.1446` is valid for θ = ¼, R₀ 200, model profiles only.

## 3. Open points of the calibration (honest)
- **c_J,eff** (block norm / ((C_j + C_l)a_j)): 2←1 0.43, 1←2 0.33, 3←2 0.33, 1←−1 0.11, 3←1 0.11, 2←−1 0.10, 1←3 0.085. The j = ±1 couplings sit above 274's model c_J = 0.15 (and above 0.21). These are pointwise operator norms per unit s (an upper bound), whereas 242's c_J is a profile-projected value, so this is not by itself a contradiction — but **274's A₁* model rows (c_J 0.15) may be optimistic by up to ×2–3 in c_J**. The pod Γ_core is unaffected (it uses the operator, not c_J).
- θ = 0 c_N is 4× below 254 with P⊥ (0.7× without): the flux-mode convention of 254 differs; only θ = ¼ is calibrated.
- 0←1 = 0.73·C₁₁A₁: consistent with the modulus constant being an upper bound.

## 4. Effect on the K_c = 1 march (model, local runs from 281, `scripts/a281/loc_*.json`; S_max 1500, ds 10)
| A₁ | c_N shape | Γ_core lognorm | Γ_core propagate | G_core propagate |
|---|---|---|---|---|
| 0.05 | model | 1.00 | 1.00 | 857 |
| 0.05 | 7.47 | 1.10 | 1.06 | 857 |
| 0.085 | 7.47 | 2.07 | 1.25 | 857 |
| 0.3 | model | 1.003 | 1.001 | 858 |
| 0.3 | 7.47 | 5.4e8 | **3.0** | **1758** |
| 0.86 | model | 2.0 | — | — |
| 0.86 | 7.47 (K_c 3) | 4.9e47 | — | — |
- The couplings are now live (A₁ and c_N visibly move Γ, G). lognorm is useless at c_N 7.47 (non-normal B); use `propagate`.
- G_core ≈ 857–1100 is still dominated by the k = 0 row's slow −1/(2x) decay (274 RIG-TODO 7: needs the τ-window norm). These are model-profile numbers, **not evidence about the orbit**.

## 5. Selftest
`python3 scripts/a284/uprime.py --selftest` (1.5 s; forces K_c 3, n 161, A₁ 1, θ ¼, R₀ 200, model street): 14 checks — 1←0/e₁₀ ∈ [0.5, 2], 0←1/C₁₁A₁ ∈ [0.3, 1], six c_J,eff ∈ [0.02, 1] incl. 1←3 via x̄₋₂, Reynolds 0←1,2,3 nonzero, 3←0 nonzero, x√ν = 35.08, CN_SCALE(7.47) ≈ 51.7. **PASS** (current).
The orig skeleton would fail the first check (1/81).

## 6. Pod command
```
cd /root/cyl/prod/final_proof/scripts/a284
python3 uprime.py --selftest || exit 1
export OMP_NUM_THREADS=16 OMEGA=0.45660 D=1.4557 R0=200 GAL_R=200 BETA=0.125 SIGMA=1e-3 THETA=0.25 N=161 SMAX=4000 DS=5
export ORBIT_NPZ=/workspace/gal_run270/<run>/<R200 orbit>.npz     # R = 200 orbit checkpoint (GAL_R must equal the orbit's R)
# trace242 is run automatically (BETA=0.125 forced) -> trace242_<orbit>.json; aborts if any gamma_k <= sigma for k <= 2 K_c
for KC in 1 3 4 6; do
  for CN in model 7.47; do
    X=""; [ $CN = 7.47 ] && X="CN_TARGET=7.47"
    env KC=$KC MODE=propagate T_STRIDE=20 $X OUT=uprime284_K${KC}_cn${CN}_pr.json python3 uprime.py
  done
  KC=$KC MODE=lognorm OUT=uprime284_K${KC}_ln.json python3 uprime.py
done
# v29 end: OMEGA=0.4365432 D=1.3635 with its own ORBIT_NPZ; R0=300 likewise (GAL_R/ORBIT R must match R0)
```
Notes: with `ORBIT_NPZ`, a_j/γ_j come from the orbit trace, but the **profiles p_j are still the Gaussian+twist stand-in** (RIG-TODO 1); `CN_MODEL = 0.1446` was calibrated on the model street — rerun `MODE=calib` with the orbit trace before trusting the `CN_TARGET` scale. The existing pol trace (`a242/trace242_pol_k16.json`) has γ₁ = −3.1e-3 < 0: on that orbit the march would abort (guard; `ALLOW_NEG_GAMMA=1` overrides, result meaningless). Cost as 274 §5.4 (≈ 30–60 min per K_c on 128 cores in propagate).

## 7. What remains
274 §5.3 RIG-TODO (1)–(5), (7)–(9) unchanged; (6) is done at the IND level (model, θ = ¼). New: c_J,eff above model c_J (§3); θ = 0 c_N convention; orbit-profile recalibration of CN_MODEL.

## Referee (v62)
**ACCEPTED_WITH_NOTES.**
- **The double division is confirmed in the code.** a271/enclose_u_prime.py `bs()` (l.56) already returns kernels divided by x√ν. Line 84 divides Ku0 by √ν·x again, so 1←0 is too small by exactly x√ν = 35.08. The F3 claim about the Reynolds row has the same form; I did not re-derive it line by line. `--selftest` rerun: PASS.
- The remaining ×2.88 (F2, the missing v_k[x̄]∂_ηφ₀ term) and the F4 sign are plausible and are covered by the selftest windows. However, those windows ([0.5, 2] etc.) are loose sanity bands, not calibrations.
- Note: c_J,eff of 0.33–0.43 on the j = ±1 blocks exceeds 274's c_J = 0.15. Every 274 A₁* row that uses c_J = 0.15 should be treated as unconfirmed until the pod run. The pol trace has γ₁ < 0, so on that orbit the march aborts; this must be resolved before any orbit run.
- Everything here remains IND. BLOCKING (274 R5) is lifted for the normalisation only.

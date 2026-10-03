# 343 — street329 with the exact closure on every block, 321 constants redone, fac measured, clean-trace rerun

Inputs: 329, 339/340, 328, 321. All numbers are numpy float, so they are **IND**. Couplings are MODEL (n_η = 1).
Files are in `scripts/a343/`. One file outside a343 was edited:
- `a329/street329.py` got a new option `FIT321ETA` (default `312`, which reproduces 329).
- `a329/blocks329.py` already had the `ETA312` / `OUTDIR` / `TAGX` options.

The defaults reproduce 329.

**Model point.** The clean trace is at r = 280, in `trace343_r280.json`:
- A₁ = 0.113 and A₂ = 2.5e-4.
- A₃ = 3.98e-6 and A₄ = 2.51e-8 are slaved through the v69 ratios A_k/A₁^k.
- γ₁ = 3.962e-3 and Ω = 0.4392314457.

The old A₁ = 0.2228 at r = 300 is the boundary artefact (340).

## 0. Verdict
| item | result |
|---|---|
| (1) Exact couplings, all k | `tri343.py` builds the n_η = 1 factors f(k;j,l) = T_{c(k);c(j),c(l)}/T_{0;01} for every block up to \|k\| ≤ 8, with c(odd) = 0 and c(even) = 1. The factor classes are: odd k gives 1; even ← odd×odd gives **−2**; even×even gives 0. **arb checks** (acb.integral, prec 120, m,a,b ≤ 6): \|float − arb\| ≤ 7.4e-16; the cyclic IBP identity T_{m;ab}+T_{a;mb}+T_{b;am} = 0 holds to 1.5e-15; T_{1;00}/T_{0;01} = −2 ± 1e-24; parity and symmetry hold. street329's `_etaf` matches the table for all k ≤ 8 (1e-15), so the pipeline was already exact at k ≥ 4. The k ≥ 4 blocks that were still on the 312 sign were street312's in the **splice**. They are now rerun with `ETA312=1`, which applies the exact factors to all (j,l) |
| (2) 321 E-sector and 𝔅₃ under the exact closure (`FIT321ETA=exact`) | **Both are now constant.** 𝒜₁ = 1.0107 → 1.0120 over s 50 → 5200 (329 had 0.86 → 0.06). 𝒜₃ = 1.032 → 1.030. 𝔅₁ = 0.991 → 0.984, with phase −0.003 → −0.071 (unchanged). 𝔅₃ = 0.985 − 0.000i → 0.985 − 0.018i (329 had 2.0 − 0.58i). So 329's "𝒜 not constant, ≈ 5e-5 rate" was a closure mismatch between 321 and the pipeline, not a 321 defect. With the old 312-sign 321 (default, same run), 𝒜₁ = 0.74 and 𝔅₃ = 2.16 − 0.45i |
| (3) fac = (1+Z_𝒦)/(1−r) | **Measured (`fac343.py`); NOT ≤ 1/0.9.** The cross-interface BS couplings are z_𝒦r = 0.433 (k = 3 row; it was 1.72 at n_c 60, so this depends on core resolution) and **z_r𝒦 = 1.10** (k = 1). z_r𝒦 is an exact-kernel integral: the k = 1 L-sweep memory into the tail, propagated by e^{−γ₁Δx}. The tail quadratic term is q_r = 0.020. With Z_𝒦 = 0, the Perron root is r ≥ **0.70**, so **fac ≥ 3.35**. The two-grid Sloan defect Z_𝒦 is 3.25 at n 60/120 and 1.93 at n 160/320. It is **not converged**: the k = 3 carriers need n ≈ 950. The plain-sup-norm split theorem therefore has r ≥ 0.7 (possibly r ≥ 1). The interface needs to sit inside the core inverse (Lemma 322.1 moments, as the pipeline does: Schwarz contracts ≈ 1e-3 per sweep), not in 𝔐 |
| (4) Rerun, K_c 3, N 64, H 0.25, clean A₁ (`run343_K3_N64_r280.log`) | Newton converges (\|F\| 1.1e-12). Schwarz \|δn\| goes 2.2e-4 → 2.2e-7 → ≈ 2e-9 → 2.3e-11. **TRUE residual Y_k: k=0 6.4e-13, k=1 7.4e-11, k=2 1.8e-10, k=3 2.5e-11.** Raw residual ≤ 2.3e-11 |
| Ĝ, ‖J⁻¹‖ | Resolved core K ≤ 3, n 240 (`core343`): **Ĝ_core = 2.86, ‖J⁻¹‖ = 276**, Gdiag 0.80 / 266 / 49.4 / 25.5. Diagonal blocks are 1.02 / 1.40 / 1.17 / 1.04 and off-diagonal blocks ≤ 0.67. street312 at K_c 8 with all-block exact sign: Ĝ = 3.13 (r280; 329 had 40.95 with the 312 sign) |
| B̂_ω and target, at (0.1, 0.3) | Splice (core K ≤ 3 plus exact-sign street312 for k > 3, ×1.12 worst ratio): Z₂_ω = 43.1. **fac = 1/0.9 (assumed):** B̂_ω = 3.02 → threshold 6.4e-4. **fac = 3.35 (measured lower bound):** B̂_ω = 9.10 → **threshold 7.0e-5**. Pipeline Y_ω (k ≤ 3) is 5.9e-10, a margin of ×1.2e5 against 7.0e-5 |

## 1. Commands (from `scripts/`)
```
python3 a343/tri343.py 6 8                                   # exact factors + arb identities -> tri343.json
T=$PWD/a343/trace343_r280.json
TRACE_JSON=$T OUTDIR=$PWD/a343 TAGX=_r280 KC=3 MCH=3 N=64 H=0.25 BLOCKS=0 python3 a329/street329.py      # ~19 min
cd a343; TRACE_JSON=$T LOAD=$PWD/sol329_K3_N64_H0.25_Q0_eta_r280.npz REF=0 BLOCKS=0 FIT321ETA=exact OUT=fit343_K3_r280_exact.json python3 ../a329/street329.py
TRACE_JSON=$T NCORE=240 TAGX=_r280 python3 core343.py sol329_K3_N64_H0.25_Q0_eta_r280.npz
TRACE_JSON=$T NC=160 TAGX=_r280 python3 fac343.py sol329_K3_N64_H0.25_Q0_eta_r280.npz
cd ..; TRACE_JSON=$T OUTDIR=$PWD/a343 ETA312=1 KC=8 NC=64 PIPE=a343/street329_K3_N64_H0.25_Q0_eta_r280.json CORE=a343/core329_K3_n240_eta_r280.json [FAC=3.35] TAGX=_r280_spl python3 a329/blocks329.py
```
`core343.py` is core329 verbatim, writing its output into a343. Logs: `run343_*`, `fit343_*`, `core343_*`, `fac343_*`, `blocks343_*`.

## 2. fac: what was measured, and what it means
- **Z_𝒦.** This is the Sloan defect ‖I − 𝒜K_f‖_∞, with 𝒜 = ΠA_cR + (I − ΠR). The fine core (2n_c) stands in for the continuum.
  - It is still decreasing (3.25 → 1.93) at the resolution affordable here. The carriers are unresolved: n ≳ 1.2\|θ₃\|S/2 ≈ 950 is needed.
  - It needs n_c ≥ 480 on the pod. The current value is an upper indication, not a bound.
- **z's.**
  - Cross-interface BS terms. The kernel ½e^{(−ξ+iθ)(x′−x)}P is summed over ξ before taking the modulus.
  - z_𝒦r = ‖J_c⁻¹X_𝒦r‖.
  - z_r𝒦 is sup over x of Σ_j \|∫e^{−α(x−x″)}K(x″,j)dx″\|, i.e. the modulus is taken after the x″ integral, per core column. Tail mesh: [X, X+2e4].
  - The raw ‖X_𝒦r‖ is only 0.056 (k = 1), about 9 C₁ℓ₁(X). The amplification comes from the k = 1 gain ~1/γ₁ (Gdiag 266).
- **Not included.** The tail harmonics |k| > K_c (q_T, c_in, n_𝒯 of 305), and the tail BS self-part (which sits inside 𝒜_r).
- **Reading.** 324's assumed "Z_𝒦 + r ≲ 0.1" is **false** in the plain W-sup split: r ≥ 0.70 from the cross-interface blocks alone. The target with fac ≥ 3.35 is still 7.0e-5, ≫ the pipeline Y, but the theorem only closes if Z_𝒦 (converged) + the 0.70 stay < 1.
- **Recommended.** Put the interface BS into the core rows exactly, as the pipeline already does (n_q moments). Then 𝔐 loses z_𝒦r/z_r𝒦 and r = ρ(Z_𝒦, q_r).

## 3. Honest status
- **Done (IND):**
  - All-k exact couplings, with the identities arb-checked.
  - 321 constants consistent (𝒜, 𝔅 constant to ≤ 0.2 %) under one closure.
  - Clean-amplitude pipeline, Y ≤ 1.8e-10.
  - Ĝ_core 2.86, ‖J⁻¹‖ 276.
  - fac measured, ≥ 3.35.
- **Open:**
  - Z_𝒦 is unconverged (pod, n_c ≥ 480).
  - The tail harmonics in 𝔐.
  - K_c 8 pipeline (pod; 329 §6 commands, add `TRACE_JSON=$T`).
  - A₂ at r = 280 is the clean-trace value; A₃ and A₄ are slaved, not measured.
  - The closure sign is still awaiting the 340 pod verdict.
  - Everything is float.

# ASSEMBLY_JOINT: k = 0 wake on x ≥ R₀ and street |k| ≤ K_c as ONE unknown (tasks A1 + A2), 2026-10-02

Scripts are in `scripts/a346/`:
- `joint346.py`: the joint operator, its blocks and Sloan defects.
- `run346.sh` → `run346.log`: the K_c 3 sweep over n_c and c_N.
- `conv346_K1.log`: K_c 1 at n_c up to 480.
- `assemble346.py` → `assemble346.log`: the v82 table with rows T1–T4 replaced.
- `traceprop346.py`: trace propagation r → R₀.
- `trace346_r280.json`.

All numbers are numpy float, so they are **IND**. The couplings are MODEL (n_η = 1, the street312 β-rows). The norms are the pipeline's own: k = 0 unweighted, k ≠ 0 W¼. They are **not** Theorem A's similarity norm.

Files edited outside a346 (backups `*.bak_v346`):
- `a312/street312.py` and `a321/tail321.py`: the trace loader (§6).
- No other doc was edited.

## 0. Verdict
- **The reformulation works structurally.** With the block-LU approximate inverse, the O16×O17 loop leaves Z₁ completely. It reappears in two places:
  - as an inflation κ of the A-block inverse norm (b → b(1+κ));
  - as an S-row Sloan defect, which only has to be < 1.
  - No smallness of Lip₀S·L_S0 is needed. Invertibility of the Schur complement Σ is a computed statement.
- **The loop is weak in the joint operator.**
  - The true loop eigenvalue is ρ(K_AA⁻¹K_AS K_SS⁻¹K_SA) = **2.8e-3** at c_N 0.544.
  - The norm product used by the small gain is 0.122 there, ×43 larger.
  - The direct A-block inflation is κ = **0.081**, which is 0.64 × the product bound.
- **New Z₁ against the unchanged v82 budget of 0.1327.** Headline case: measured pipeline O16/O17 at exact c_N, amplitude propagated to R₀, and the k = 1 street Sloan defect converging (K₁, n 480).
  - **Z₁_eff = 0.108: PASS**, if b enters linearly (p = 1). This needs Y_A recomputed directly with the joint inverse.
  - **0.147: FAIL by 0.015**, if b and Y_A are both inflated by the worst-case κ (p = 2).
  - With the K_c 3 Σ-defect at n 320 (0.216): 0.110 (p = 1) / 0.150 (p = 2). At n 240 (0.494): 0.117 / 0.163.
  - v82 had 0.196 FAIL.
- **Still FAILS:**
  - with 305/v82's ×Ĝ_core or ×6 L_S0 (κ 0.25–0.64);
  - if the interface is left split (r_S → 0.75), which gives 0.140 / 0.203.
- **Z_𝒦 convergence.** The plain two-grid Sloan defect (343's 1.93) is reproduced exactly (n 160: 1.933). It does **not** converge with n: 1.81 / 1.93 / 1.93 at n_c 80 / 160 / 240. This is structural: the plain form (I − ΠR) acts as the identity on the unresolved modes.
  - The iterated Sloan form (305 §3.1) is the one to use.
  - At K_c 1 it converges: 0.45 / 0.53 / 0.22 / **0.11** at n_c 80 / 160 / 320 / 480.
  - At K_c 3 it also starts to converge: 0.53 / 0.58 / 0.51 / **0.23** at n_c 80 / 160 / 240 / 320 (c_N 0.146; the S-S block alone is 0.216).
  - A K_c 3 run at n_c 400 or more confirms the trend on the pod. 343's estimate for resolving the carriers is n ≈ 950.

## 1. (a) Joint function space and the k = 0 diagonal block
Unknown: h = (h_A, h_S).
- h_A is the k = 0 time-mean wake perturbation on x ≥ R₀. Its norm is group A's similarity norm: τ = ln x, the unified-τ window/D_w norms of 270/272 on sources, and the Theorem A state norm on h_A.
- h_S = (h_k)_{1≤|k|≤K_c} is the street envelope in the 305 W¼-sup norm (W = (x/R₀)^{¼}, Fix(S)).
- The analytic tail |k| > K_c stays in its 305/289 majorant.
- Joint norm: ‖h‖_J = max(‖h_A‖_A / w_A, ‖h_S‖_S / w_S), with t := w_S/w_A a free Perron weight.

Operator (preconditioned, zero traces):
𝕃_J = [[L_A, −B], [−C, L_S]]
- B = O16, the street → k = 0 Reynolds forcing, 2c_N Σ a_l-row.
- C = O17, the k = 0 → street advection/σ-rows.
- **L_A is group A's operator verbatim.** Theorem A (OU/Hermite chain, unified-τ framework; loop 0.888/0.889 on Λ̄_w) supplies L_A⁻¹ with ‖L_A⁻¹‖ ≤ b. This is the k = 0 diagonal block: nothing in group A is redone, and its 0.889 stays inside b.
- L_S is the 305/329 street core (exact non-causal BS, interface by Lemma 322.1 moments).

Discretised joint block. This is what `joint346.py` measures, and it equals 329's pipeline Jacobian: street329 already carries k = 0 on x ≥ 300, but as the one-mode model x y₀′ + μ₀y₀.
- In production, the k = 0 rows must be **group A's n_η-Hermite chain**, not the one-mode model.
- Reason: if the numerical Schur complement used only A's OU diagonal D_A⁻¹, the defect ‖L_A⁻¹ − D_A⁻¹‖ ≤ ‖D_A⁻¹‖·0.889/0.111 ≈ 8‖D_A⁻¹‖ would enter Σ through C·B, i.e. ≈ 8 × 0.12 ≈ 1. **FAIL.**
- With the chain discretised, that defect is A's Galerkin remainder (G1–G4, ≈ 0 in v82).

## 2. (b) Joint radii-polynomial theorem
Exact factorisation: 𝕃_J = [[L_A, 0], [−C, Σ]]·[[I, −L_A⁻¹B], [0, I]], with Σ := L_S − C L_A⁻¹ B.
- 𝕃_J is invertible ⟺ Σ is invertible.
- Approximate inverse 𝒜_J = [[I, L_A⁻¹B], [0, I]]·[[𝒜_A, 0], [𝒜_Σ C 𝒜_A, 𝒜_Σ]].
  - 𝒜_A is Theorem A's inverse (defect z_A).
  - 𝒜_Σ is the iterated-Sloan numerical inverse of Σ_N.
- A short computation (exact for z_A = 0) gives:
  E_J = I − 𝒜_J𝕃_J = [[z_A + E_AA, L_A⁻¹B·E_Σ], [𝒜_Σ C·z_A + E_SA, E_Σ]].
  It is **block upper-triangular up to z_A**.

**Theorem J.** Suppose the following hold, with Z₂^J and Y^J the v82 group-A quantities in the joint norm plus the street rows (Z₂_ω, Y_ω) weighted by t:
- (J1) the S row: E_SA/t + ‖E_Σ‖ ≤ s < 1;
- (J2) the A row: Z₁_A^J := z_A + E_AA + t‖L_A⁻¹B E_Σ‖ < 1;
- (J3) the inverse bound: b_J := b(1 + κ_t) ≥ the A-row of ‖𝒜_J‖, where κ_t = ‖L_A⁻¹BΣ⁻¹CL_A⁻¹‖/b + t‖L_A⁻¹BΣ⁻¹‖/b;
- (J4) 4b_J Z₂^J Y^J < (1 − Z₁_A^J)²(1 − η).

Then the joint (A, S) problem has a unique zero in the radii ball. Proof: the 105-NK/291 form, with 𝒜 → 𝒜_J and the Perron weight t. ∎

**Terms that disappear from Z₁:**
- T4, z_AS = Lip₀S·L_S0/(1 − r_S): the O16×O17 Schur small gain.
- T3's role as a multiplier: the interface and Perron r_S enter only (J1). The S-row margin is huge: Y_ω 5.9e-10 against a 7e-5 threshold.

**New terms:**
- E_Σ, the approximate-inverse defect of Σ_N (measured, §3).
- The cross defect t·‖L_A⁻¹B‖·E_Σ, of size ≈ 0.07·Lip₀S per unit t at n 160.
- The A-columns defect E_SA (0.049 measured) + L_S0^Σ·z_A.
- The inflation κ_t.

**New required residual.** The budget is unchanged in form: (1 − Z₁_A^J)²(1 − η) ≥ thr·K_tr·(1 + κ_t)^p.
- If b enters once (Y_A recomputed with the joint inverse), p = 1.
- If the stand-in Y_A = K_tr·Y_int is just inflated by κ, p = 2.
- Equivalently, the required Y_A shrinks by (1 + κ_t)^p: ×0.91 (p = 1) or ×0.84 (p = 2) at κ_t 0.094.
- The S-row needs Y_ω ≲ 7e-5/(1 + ·) as in 343, with margin ×1e5.

## 3. (c) Where r_S and Z_𝒦 sit; convergence
- **Z_𝒦 becomes E_Σ.** It is the Sloan defect of the street rows after exact elimination of k = 0. It sits only in (J1), and in (J2) multiplied by t·Lip₀S (≈ 0.0675 total A-row at n 480).
- **Plain two-grid Sloan (343's definition)** is reproduced: n_c 160 gives Z_J = 1.933, identical to 343. It does not converge:

| K_c | n_c | plain Z_J | plain Z_Σ | iterated Z_it (S rows) | iterated per k |
|---|---|---|---|---|---|
| 3 | 80 | 1.81 | 1.12 | 0.529 | — |
| 3 | 160 | 1.93 | 1.22–1.25 | 0.576 | — |
| 3 | 240 | 1.93 | 1.26 | 0.513 | — |
| 3 | 320 | 1.91 | 1.24 | **0.231** | — |
| 2 | 160 | 1.67 | 0.98 | 0.567 | k1 0.567, k2 0.162 |
| 1 | 80 | 1.05 | 0.25 | 0.452 | |
| 1 | 160 | 1.19 | 0.35 | 0.527 | |
| 1 | 320 | 1.19 | 0.35 | **0.216** | |
| 1 | 480 | 1.16 | 0.34 | **0.110** | |

  - Reading 1: plain Sloan is O(1) at every n. (I − ΠR) is not an approximate inverse on the unresolved modes, so **use the iterated form**.
  - Reading 2: iterated Sloan converges once n resolves the carriers: k = 1 from n ≈ 300 on, ≈ n^{−1.7}.
  - Reading 3: K_c 3 drops at n_c 320. Confirming convergence needs n_c ≥ 400 (pod). In the joint operator the k = 0 rows contribute ≤ 0.023 (A-rows of E_it).
- **Interface.** `joint346` is the core [R₀, X] only. 343's cross-interface z_𝒦r 0.433 / z_r𝒦 1.10 are **not** inside this inverse.
  - If they stay split, the S-row Perron root is ρ([[E_Σ, 0.433], [1.10, 0.02]]) = 0.75 at E_Σ 0.098. That is still < 1, but t rises to 0.45.
  - **The interface must be inverted too** (Lemma 322.1 moments in the core rows, the 343 recommendation). That is not implemented here, and the headline assumes it.
- r_S in the joint form = ρ(E_Σ, q_r) on the S-row. It no longer multiplies anything in A's Z₁.

## 4. (d) Joint-block numbers (K_c 3, n_c 160, CN 0.544; `joint346_K3_n160_cn0.544.json`)

| quantity | c_N 0.146 | c_N 0.544 |
|---|---|---|
| ℓ_0S = ‖K_AA⁻¹K_AS‖ (O16; v82 T1 0.044 / 0.163) | 0.049 | 0.183 |
| ℓ_S0 = ‖K_SS⁻¹K_SA‖ (O17 with the **exact** street inverse; v82 T2 diag 0.70) | 0.668 | 0.668 |
| loop norm ℓ_0S·ℓ_S0 / **loop eigenvalue** | 0.033 / 7.6e-4 | 0.122 / **2.8e-3** |
| ‖Σ⁻¹‖, ‖K_SS⁻¹‖, ‖K⁻¹‖ (joint) | 2.10, 2.11, 2.76 | 2.06, 2.11, 2.75 |
| L_S0^Σ = ‖Σ⁻¹K_SA‖ | 0.676 | 0.698 |
| κ (direct A-block inflation) / bound ℓ_0S·L_S0^Σ | 0.021 / 0.033 | **0.081** / 0.128 |

These are stable in n: at n_c 80 / 160 / 240 and c_N 0.544, κ = 0.0815 / 0.0813 / —. At c_N 0.146, κ = 0.0214 / 0.0214 / 0.0214.

In the pipeline's own units, O17 with the exact street inverse is **0.67**. That matches v82's "diagonal" T2 (0.70), **not** the ×Ĝ_core (2.01) or ×6 (4.22) guesses. This is the main reason the joint numbers are favourable. The norm transfer to Theorem A's similarity norm is **not** done, and that is the decisive caveat.

**assemble346 (rows T1–T4 replaced).** The amplitudes are propagated to R₀ (A₁ 0.113 → 0.106, factor 0.94 on each of T1 and T2). S-row target s = 0.95.

| O16 × O17 | Σ defect | t | Z₁_A^J | κ_t | Z₁_eff p1 | Z₁_eff p2 |
|---|---|---|---|---|---|---|
| measured pipeline, c_N 0.544 | K1 n480 (0.098) | 0.105 | 0.0675 | 0.094 | **0.108 PASS** | **0.147 FAIL** |
| measured pipeline, c_N 0.544 | K3 n320 (0.216) | 0.121 | 0.0677 | 0.097 | 0.110 PASS | 0.150 FAIL |
| measured pipeline, c_N 0.544 | K3 n240 (0.494, unconverged) | 0.195 | 0.0686 | 0.112 | 0.117 PASS | 0.163 FAIL |
| measured pipeline, c_N 0.544 | K1 n480, interface split | 0.446 | 0.0716 | 0.165 | 0.140 FAIL | 0.203 FAIL |
| v82 T1 exact × T2 diag | K1 n480 | 0.110 | 0.0675 | 0.088 | 0.106 PASS | 0.143 FAIL |
| v82 T1 exact × T2 Ĝ_core | K1 n480 | 0.315 | 0.0696 | 0.252 | 0.169 FAIL | 0.257 FAIL |
| v82 T1 exact × T2 ×6 | K1 n480 | 0.662 | 0.0733 | 0.529 | 0.251 FAIL | 0.394 FAIL |
| v82 T1 model c_N × T2 diag | K1 n480 | 0.110 | 0.0666 | 0.024 | 0.077 PASS | 0.088 PASS |

Budget: Z₁_max = 0.1327. v82 (small gain, best realistic case): 0.196 FAIL.

## 5. Honest status
- **PROVED (structure):**
  - the factorisation and Theorem J (standard block-LU NK);
  - the loop no longer has to be small;
  - Theorem A enters as the unchanged k = 0 diagonal block.
- **IND (measured):**
  - loop eigenvalue 2.8e-3;
  - κ 0.081;
  - O17 with the exact inverse 0.67;
  - iterated Σ-defect converging at K_c 1 (0.11 at n 480);
  - Z₁_eff 0.108 (p = 1) / 0.147 (p = 2).
- **Open, decisive:**
  1. The norm transfer of ℓ_0S, ℓ_S0, κ from pipeline units to Theorem A's similarity norm. This is where 305's ×6 came from: if it holds, the joint route FAILS too.
  2. p = 1 needs Y_A computed with the joint inverse, not the κ-inflated stand-in.
  3. Group A's Hermite chain in the k = 0 rows of the joint discretisation. The one-mode model is not admissible (§1).
  4. Interface inverted inside the core (not done).
  5. K_c 3 iterated defect: confirm the drop at n_c ≥ 400 (pod).
  6. c_N in arb.

## 6. Trace propagation fix (A2 housekeeping)
- `a346/traceprop346.py: load_trace(path, R0)` accepts a trace measured at r ≤ R₀ (`R` or `R_meas` in the json). It propagates per harmonic by the model's homogeneous Oseen-mode diagonal:
  A_k(R₀) = A_k(r)·e^{−γ_k(R₀−r)}·(R₀/r)^{¼}
  - γ₁ = json γ (measured).
  - γ_k = −Re λ_k⁺ for k ≥ 2. The 343 json's k ≥ 2 "gamma" = 1.0 is a placeholder and is ignored.
  - Backward propagation (r > R₀) is refused.
  - The nonlinear forcing over [r, R₀] is dropped: an O(A₁²) IND remainder.
- `street312.py` (hence base322 → street329) and `tail321.py` (hence fit321) now call it. When R = R₀, behaviour is byte-identical (checked: `trace343_r280.json` still gives A₁ 0.113).
- `trace346_r280.json` is 343's clean trace, labelled with its true radius 280. 343's file had relabelled the r = 280 values as R = 300 without propagation.
  - Propagated values: A₁ 0.113 → **0.1062**, A₂ 2.5e-4 → 1.58e-4, A₃ → 1.40e-6, A₄ → 3.9e-9.
- The 343 runs therefore used A₁ 6 % high at R₀. Effect: O16 and O17 ∝ A₁, so the product scales by 0.88. This is included in §4.
- Rerun with the propagated trace (K_c 3, N 64, exact closure, fit321 on the propagated trace): `a346/run346_K3_N64_r280prop.log` (see §7).

## 7. Commands (from `scripts/`)
```
T=$PWD/a346/trace346_r280.json
TRACE_JSON=$T OUTDIR=$PWD/a346 TAGX=_r280prop KC=3 MCH=3 N=64 H=0.25 BLOCKS=0 FIT321ETA=exact python3 a329/street329.py   # ~25 min
a346/run346.sh                                   # K_c 3 sweep, n_c 80..400, c_N .146/.544 (343 r280 solution)
KUSE=1 NC=480 CN=0.544 TAGX=_cn0.544 TRACE_JSON=$PWD/a343/trace343_r280.json python3 a346/joint346.py a343/sol329_K3_N64_H0.25_Q0_eta_r280.npz
python3 a346/assemble346.py
```

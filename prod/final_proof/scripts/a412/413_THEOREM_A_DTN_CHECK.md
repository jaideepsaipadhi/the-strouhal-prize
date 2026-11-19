# 413: Can the Theorem-A exterior be evaluated from traces with existing code and used as gal's outer BC? (No. Doc 412 stands.)

Status: 2026-11-18. Check (reading code and docs; no new runs). This answers the proposal at the end of 412's discussion: replace the W build with "Theorem-A DtN as outer rows".

## Pieces the Theorem-A exterior needs, and what the repo has

| piece | needed accuracy at R₀ ≈ 100 | existing code | status |
|---|---|---|---|
| k = 0 linear part f₀[τ] (exact Oseen extension of the trace) | exact | DtN rows (313, arb tables) | available. **But 410 shows it changes Ω by only 3e-4.** The 4.5 % error is not here |
| k = 0 nonlinear part f₂, k₁ (Theorem-A fixed point) | ~1e-7 relative | agrp_* are **constant bounds** (arb Γ, Z2_par, C_T̃), not field solvers. A marching BL evaluator (411 bl.py) misses the orbit by 6 % at x = 120 and 16 % at x = 160 | **not evaluable**. The Theorem-A correction is 205 §1.1 (b)/(c): O(10⁻¹) and O(ε₀), i.e. not small. Evaluating it accurately means solving it |
| k ≠ 0 street (312/329/343) | ~1e-7 relative | the street solver uses **MODEL couplings with n_η = 1** (one η-profile per harmonic, 343 header). It is calibrated at r = 280 (A₁ = 0.11). 312 has **no solution branch** at A₁ ≈ 0.5 in this envelope model | **not evaluable as physics**. It is a proof-side structural model, not a field evaluator. At R₀ = 100, A₁ is larger still |
| k = 0 ↔ k ≠ 0 coupling (Reynolds stress) | needed: 411 measures 24 % of ν∂_yyū at x = 100 | only the O16 model row (κ₀ calibrated) | model only |

## Verdict
- The "Theorem-A DtN" is not a cheap operator sitting in the code. Its k = 0 linear part exists but is not the problem (410).
- Everything that carries the 4.5 % error is the nonlinear wake plus street, with η-structure and mean–street coupling.
- To evaluate that accurately from traces, one has to **solve the time-periodic exterior problem in wake coordinates**, which is exactly 412's W. The "2–3 sessions, mostly existing" estimate in my reply was wrong and is withdrawn.

**Gained by the check.** W is also the missing piece behind the street blocker:
- 312's fold and 343's n_η = 1 MODEL couplings are both artefacts of projecting the street onto one η-profile.
- W resolves η (N_η ≈ 50), so its stage S2 gives the true street field, and the street constants could then be measured on the true field instead of the envelope model.
- So 412 is the single remaining construction item. It serves:
  - domain = R₀ (409/410);
  - the angular-resolution residual (408);
  - EXT-XBAR (205 (d)/(e));
  - a model-free street (312/343).

**No mathematical shortcut found.** Options considered:
- (i) Treat the nonlinear exterior as a perturbation in the NK Z-bounds instead of in x̄. The residual it leaves is O(ε₀·0.1) ≫ the 1e-6 Y-target.
- (ii) Grow the domain with uniform-Oseen rows. 409's rate (×0.16 per 40 units) puts the domain near R ≈ 400 for a 1e-8 Ω error, with M ≳ 500 (wake angle ∝ √(ν/x)). That is far costlier than W's polar r ≤ 30.
- (iii) A closed-form exterior ansatz. Its defect is 600× too large (205 §1.1(a)).

Next: 412 S1 (steady k = 0 in W, inflow from the R180 orbit at x₀ = 100).

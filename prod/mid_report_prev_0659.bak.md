# MIDDLE_REPORT — bridging lemmas, Route B (Re=50 cylinder, NK)

Sources: MIDDLE_LOG.md (about 45 items, 1258 lines), mid_* files, ASM_THEOREM.md, MORNING_RUNS.md. Nothing was run to write this report.

**Standing direction (from the user, to all 15 agents).** Hand over a computation only when you are absolutely sure, and the referee agrees in MORNING_RUNS.md, that the small run will close a specific gap. Otherwise leave the run and keep working on the gap mathematically.

**MORNING_RUNS status.** The middle team added no PROPOSED entries, so there is nothing APPROVED from the middle team. The only entries in MORNING_RUNS are from the forward team (spec_orbit, ccert k1/k2). Both are WITHDRAWN or REJECTED.

## 1. Bridging lemmas: status

**Accepted (ACCEPTED or ACCEPTED_WITH_CAVEATS). Proved mathematics, constants still to be filled.**

**Time tail (N5.3)**
- mid-lemma1-t, -hilbert, -fix, -inputs, -c3-propagate.
- Tail resolvent: ‖D⁻¹‖ ≤ C_f/(k₀Ω − Y₀), with Y₀ = a√(G_s/ν) + G and C_f = 1 + a/(2√(νG_s)).
- The DtN must use the k-dependent symbol γ_k. The steady symbol fails (mid-dtn-transfer, mid-dtn-bound).
- mid-adj-check: the same constants hold for 𝒟*, so 𝒟 is onto.
- mid-n53-rewrite: the N5.3 leaf is rewritten.

**Spatial tail (N5.4)**
- mid-coercive: velocity-energy coercivity on |n| ≥ n₀. μ = ν(1 − max(β/(n₀²−4), 1/Λ)).
- The vorticity-L² form is unprovable at the wall.
- M* ≈ 20–30 is unsupported. n₀ is about 37–73 (INDICATIVE).
- mid-coern-crossterms: accepted on the annulus only.
- mid-hw-full: Lemma HW (per-harmonic to full W). The condition is κ_W < μ₀.
- mid-coern-exterior-far: accepted for k ≠ 0 only.

**Truncation and norms (N2, N4, N5.5)**
- mid-norms: weighted-sup Banach algebra with constant 1. Fix(S) equivariance holds for all rows.
- mid-trunc: ℓ¹_ρ algebra. R_K is finite and exact. Th³ clearing gives finite bands. Theorem T4 is the master bound.
- mid-trunc-bdry, mid-tb-mweight, mid-tb-theta:
  - The m′² column factor is needed.
  - At ρ_x = 1, b_bdry = Θ(1), so θ < 1 is NOT proved in general.
- mid-tb-scalar: scalar rows add 0 to B_bdry and to C.
- mid-dxi-tail:
  - With the old weight, d_ξ = ∞.
  - Fix: use the Y weight ρ^j(j+2).
  - With that weight, d_ξ is conditional on the operating point.
- mid-ty-transfer, mid-ty-basis, mid-mixed-scaling, mid-ms-fix-S-norm, mid-normtransfer, mid-nt-pnorm-ratify, mid-nt-hilbertP: the norm-transfer constants.
  - E_Q = 1.515 at R = 100 (original rows).
  - E_ts into Ỹ is ∞.
- mid-r2-omega-row: the dual norm T′_b leaves the tail constants unchanged. This is a draft until forward and assembly ratify it.
- mid-htail-proof: accepted.

**Coupling, closure and bordering (N5.5, N5.0)**
- mid-coupling-divform, mid-coupling-holder, mid-prow-tested, mid-nondiv-hm1:
  - Only the transport row couples Q to P, under H1–H3. H1–H3 are not yet checked against the implemented rows.
- mid-divcert (beta2, nob, n57):
  - The canonical form is θ′ = 2^{3/4} g_B^(2) C_ext d c′.
  - E_g ≤ 3.21e3 is PROVED, for uncapped-W² data only.
  - The R = 100 prefactor was corrected to 0.6529. The old value was 2.49× too small, i.e. non-conservative.
- mid-n55-product-rewrite: 3-factor closure θ = ‖A⁻¹B‖·‖D⁻¹‖·‖C‖ < 1, with B_P = (a+gd)/(1−θ) and B_Q = d(1 + cB_P).
- mid-phase-VV: the bordered phase block gives δ_B ≤ β*/(1 − β*p), which does not depend on the residual. Without bordering, q < 1 is impossible at an exact orbit.

**Exterior and walls (N5.6)**
- mid-exterior, mid-extension, mid-ext-pm1, mid-ext-debye (fix, norm):
  - Debye remainder block ρ̂ = 1.59e-5 (Arb). It needs ρ_θ = 1.
  - It covers |k| ≤ 5 only.
- mid-nt-exterior-c: under the Cut convention the exterior part of C is exactly 0.
- mid-fixs-wall, mid-fixs-upstream, mid-anwall: Route 1, C_η = 0. An injectivity argument for ΠA is still needed; a fix is sketched.
- mid-cbs-k0: ACCEPTED. C_BS = ∞ at k = 0, so a₀ must be carried in X and bounded through N5.7.

**Rejected or not closed**
- mid-coerx-norm-glue: REJECTED.
  - Lemma G uses "Im z = kΩ‖v‖²", which is false for complex v.
  - This invalidates c_k and the numbers in mid-coerx-cross-k-schur, which survives only as a conditional theorem with constant 2√2.
- mid-k0-oseen-exterior: partial.
  - For U₀ = e₁ alone, ‖T₀⁻¹‖ = 1/ν = 25 exactly.
  - There is NO bound for the real wake U₀. B1–B4 show that the energy method fails.
- mid-coern-EtsEst: accepted with caveats. The k = 0 exterior stays open.

## 2. Plug-in to ASM_THEOREM (dependency tree, leaf status)

```
THEOREM
├ T1 ⇐ N                                   open (N not closed)
├ T2 regularity                            MISSING (assembly write-up; mid-divcert S9 bootstrap supports it)
├ T3 u→e1                                  PROVED given X; C_BS=∞ at k=0 ⇒ via a₀∈X (mid-cbs-k0)
├ T4 Fix(S)                                PROVED (+ mid-norms: all rows equivariant)
├ T5 non-triviality                        trivial once N closes
└ N  p(r)<0
   ├ N1 spectral orbit x̄                   MISSING — forward team; spec_orbit REJECTED as a run
   ├ N2 ‖F(x̄)‖_Y                           MISSING eval; methods PROVED (mid-trunc R_K exact, N2b/c/f)
   ├ N3 Ω̄, r_Ω                             output of N
   ├ N4 Lip(DF)≤1 / Z₂                     PROVED on P block (sum norm); mixed P/Q max-norm Lip′ NOT assembled (factor ≤2 + κ)
   └ N5 ‖A‖, Z₀
      ├ N5.0 bordering                     PROVED form (mid-phase-VV); transversality INDICATIVE (0.42)
      ├ N5.1 coupled finite LU             MISSING — comparison-matrix bound predicted to fail (ccert)
      ├ N5.2 spectral DF                   MISSING
      ├ N5.3 time tail                     PROVED math; Y₀, k₀ INDICATIVE (Y₀≈12.8, k₀≈34–48)
      ├ N5.4 spatial tail                  PROVED on annulus; exterior k≠0 ok; k=0 exterior OPEN
      ├ N5.5 Schur closure θ<1             PROVED form (n55, divcert θ′); numbers MISSING; θ<1 at ρ_x=1 NOT proved
      ├ N5.6 exterior                      k≠0: Debye |k|≤5 PROVED (Arb); |k|>5 uncovered; C_ext on D_R MISSING
      └ N5.7 k=0 Oseen+wake inverse        OPEN — only U₀=e₁ proved (1/ν); wake case unproved; upstream flux hypothesis missing
```

## 3. NK inequality with all inputs

The inequality is p(r) = Z₂r² − (1 − Z₀)r + Y₀* < 0, where Y₀* ≤ ‖A‖·‖F(x̄)‖.

| Input | Value | Status |
|---|---|---|
| Lip(DF), Z₂ | ≤ 1 (so Z₂ ≤ ‖A‖) on the P block | RIGOROUS on P only; ≤ 2 on the mixed space, not assembled |
| ‖F(x̄)‖_Y | target ≤ 1e-9 (the ASM §11 cap is < λ²/4 ≤ 4e-4); the FD orbit has 3e-2 | FD value measured; the spectral value is MISSING |
| ‖A‖ ≥ 1/\|λ_amp\| | B_base ≈ 50–100 plus ‖P_amp‖/\|λ_amp\| | lower bound PROVED (conditional); size INDICATIVE |
| Z₀: finite block | none | MISSING (N5.1) |
| Z₀: time tail | C_f/(k₀Ω − Y₀), with C_f ≈ 2.75, Y₀ ≈ 12.8, Ω ≈ 0.382 | form RIGOROUS; numbers INDICATIVE |
| Z₀: Schur θ | θ′ = 2^{3/4} g_B C_ext d c′ < 1; needs g_B·c′ < 0.011 (k₀ = 48) or < 0.0019 (k₀ = 36) | form RIGOROUS; numbers MISSING |
| E_g, E_m, E_Q | E_g ≤ 3.21e3, E_m ≤ 8.06, E_Q = 1.515 | RIGOROUS (E_g only for uncapped-W² data) |
| Debye exterior block | ρ̂ = 1.59e-5 (Arb); 9.0e-7 is conditional | RIGOROUS for \|k\| ≤ 5 |
| k = 0 inverse (N5.7) | 25 for U₀ = e₁ only | the wake case is OPEN |

## 4. Binding input

**Mathematical.** The binding input is N5.7, the k = 0 Oseen-plus-wake inverse on the exterior. No lemma for it exists. The energy method provably fails there (mid-k0-oseen, mid-coern-far). Every Schur, θ and ‖A‖ number depends on it.

**Numerical.** The binding input is x̄ (N1). Every constant (Y₀, β, g_B, c′, d, A₁, the residual) needs the spectral orbit. The residual must fall below about 4e-4, and the target is 1e-9. The FD orbit is at 3e-2 and cannot serve as the NK center.

## 5. Remaining items (assembly side)

1. N5.7: the k = 0 wake inverse. Also the upstream total-flux hypothesis (∫∫g₂ = 0) and the corrected G′ ≤ (1 + C_η)G + C′μ₂ from mid-divcert-n57.
2. Assemble Lip′ and Z₂ on the mixed max-norm X_fin ⊕ X_tail (ASM §2.2 MISSING; mid-nob caveat 1).
3. θ < 1 at ρ_x = 1. Re-audit MID_TBM §0 and MID_TB_THETA with the new Y weight ρ^j(j+2) (mid-dxi). Bound the uncleared Q-row 1/Th tails.
4. Ratify the mid_r2 dual-norm ω-row convention with the forward team.
5. Injectivity of ΠA (mid-anwall).
6. Check H1–H3 and "no PPE rows" against the implemented rows (mid-ndh). Define the residual y_Q − T·y_Poisson and bound ‖T‖.
7. The explicit extension or Gagliardo–Nirenberg constant C_ext on D_R (mid-nob caveat 4).
8. The Debye block for |k| > 5. The forward team must adopt I1–I4 (flag F1).
9. Pin down the Galdi uniqueness citation (A3).
10. T2 regularity write-up. Update EBLOCK to cite E_g ≤ 3.21e3.

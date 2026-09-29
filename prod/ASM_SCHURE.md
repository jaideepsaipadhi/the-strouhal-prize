# ASM_SCHURE: ASM_SCHUR §5.1 and the master formula in the adopted e-norm (item asm-schur-e-norm, prefix asm_schure_)

Pure mathematics. The only thing run was a seconds-long evaluation of the closed formulas in §4. No MORNING_RUNS entry.
It fixes referee ERROR 1 of asm-schur-fix-table (ASSEMBLY_LOG): §5.1 used N = a+b+c+d, but the adopted Lip proof (ASM_THEOREM §10.3) needs N_e = a+b+c+d+e.

## 1. Norms
- N_e(h) := a_h + b_h + c_h + d_h + e_h, where e = sup W|ω₀| (ASM_THEOREM §10.2).
- X₀ᵉ := the §9.1 X₀ norm plus e. X := X₀ᵉ + ‖𝓛₀ω‖_Y (graph term).
- In the Schur algebra (ASM_SCHUR §1), X₀ is the OLD norm (no e), and the SUM norm ‖p‖+‖q‖ is used on P⊕Q. That gives B₀ ≤ B_P + B_Q, with no factor κ_N = 2.

## 2. Lemma N_e [PROVED]
N_e(h) ≤ ‖h‖_{X₀ᵉ} ≤ ‖h‖_X.
Proof. ‖·‖_{X₀ᵉ} is N_e plus nonnegative ψ-graph terms (§9.1, §10.2). ‖·‖_X adds the nonnegative term ‖𝓛₀ω‖_Y. ∎
Consequences [PROVED given ASM_THEOREM §10.3]:
- ‖𝓑(h)k‖_Y ≤ N_e(h)N_e(k), because all eight monomials of §10.3 are terms of N_e(h)N_e(k). So Lip(DF) ≤ 1 in X→Y, with Y the adopted Y (k=0 row in flux+mass form).
- ‖𝓑(x̄)‖_{X₀ᵉ→Y} ≤ ‖x̄‖_X. (Here ‖x̄‖_X includes e(x̄). The earlier 6.35 did not include it.)
- For P⊕Q with each seminorm subadditive (they are sups or Wiener sums): N_e(p+q) ≤ N_e(p) + N_e(q).

## 3. Sharper e-output bound: additive, on the k=0 row only, g_B and θ untouched [PROVED on the §10.2 path]
Idea: run the whole Schur algebra (a, G = g_B·b, c, d, θ, B_P, B_Q) in the OLD norm, and add e only at the output.
Let y = (f, g) ∈ Y and v = DF⁻¹y = p + q. For the k=0 component of v, Lemma P gives e(v) ≤ C_ω b₀(v), where b₀ = sup W²|∇ω₀|. By subadditivity, b₀(v) ≤ b₀(p) + b₀(q). From the exact identity p = 𝒜⁻¹(f − ℬq), and since ℬ has range in P_b:
  b₀(p) ≤ a⁽⁰⁾‖f‖ + g_B⁽⁰⁾·b·‖q‖,  b₀(q) ≤ ‖q‖ ≤ B_Q‖y‖,
where
- a⁽⁰⁾ := ‖P₀^{b₀}𝒜⁻¹‖ (the k=0 ω-gradient ROW of the finite inverse);
- g_B⁽⁰⁾ := ‖P₀^{b₀}𝒜⁻¹P_b‖ (its band columns);
- a⁽⁰⁾ ≤ a and g_B⁽⁰⁾ ≤ g_B trivially, and both come from the same LU as a and g_B.
Hence
  **β₀ := sup b₀(DF⁻¹y)/‖y‖ ≤ a⁽⁰⁾ + (g_B⁽⁰⁾·b + 1)·B_Q,**
  **B₀ᵉ := ‖DF⁻¹‖_{Y→X₀ᵉ} ≤ B_P + B_Q + C_ω·β₀.**
This is additive, not multiplicative. It uses only the k=0 row, and it does NOT change a, g_B, θ or the θ<1 condition. The worst case β₀ ≤ B₀ recovers the (1+C_ω)B₀ of §10.4.
Q-side remark: q can have a k=0 component (Q_sp includes k=0 high spatial modes), which is why the + B_Q term appears. A sharper version replaces it with d⁽⁰⁾(1 + c·B_P), the k=0 row of 𝒟⁻¹. That requires the joint Q bound (ASM_SCHUR ERROR 2 / the asm joint-𝒟 item) to be stated row-wise, so it is not claimed here.

Lift [PROVED]: 𝓛₀v = y − 𝓑(x̄)v gives ‖v‖_X ≤ B₀ᵉ + 1 + ‖x̄‖_X·B₀ᵉ, so
  **B ≤ 1 + (1 + ‖x̄‖_X)·B₀ᵉ.**

## 4. Corrected master formula (replaces ASM_SCHUR §5 master formula)
- a, g_B, d, θ = E_ts E_st g_B b c d < 1: as before (old norm).
- B_P = (a + E_ts g_B b d)/(1−θ);  B_Q = d(1 + E_st c B_P).
- β₀ = a⁽⁰⁾ + (E_ts g_B⁽⁰⁾ b + 1)·B_Q.
- B₀ᵉ = B_P + B_Q + C_ω β₀, with C_ω ≤ 7.5 (PROVED) or ≈ 2.22 (INDICATIVE grid).
- B = 1 + (1 + ‖x̄‖_X)·B₀ᵉ.
- **CLOSE: B²‖F(x̄)‖_Y ≤ 1/2** (Lip = 1 in X→Y by §2). r ≤ 2B‖F‖. St ∈ (Ω̄ ± r)/π.

## 5. §6 table re-evaluated (formula evaluation only; all inputs INDICATIVE)
Inputs: a = 75; worst case a⁽⁰⁾ = a and g_B⁽⁰⁾ = g_B; b = c = 2.4; E = 1; sum norm. Cells give B and the ‖F‖_Y cap for three cases: (C_ω, ‖x̄‖_X) = (2.22, 6.35) / (7.5, 6.35) / (7.5, 13). The value 13 is a hypothetical ‖x̄‖_X that includes e(x̄).

| k₀ | g_B | θ | B_P+B_Q | cap (2.22, 6.35) | cap (7.5, 6.35) | cap (7.5, 13) |
|---|---|---|---|---|---|---|
| 36 | 0.1 | 0.59 | 643 | 2.2e-9 | 3.1e-10 | 8.5e-11 |
| 36 | ≥1 | ≥5.9 | FAIL | – | – | – |
| 48 | 0.1 | 0.10 | 120 | 6.2e-8 | 8.9e-9 | 2.4e-9 |
| 48 | 1 | 1.04 | FAIL | – | – | – |
| 72 | 0.1 | 0.04 | 91 | 1.1e-7 | 1.6e-8 | 4.3e-9 |
| 72 | 1 | 0.39 | 144 | 4.3e-8 | 6.2e-9 | 1.7e-9 |
| 72 | 2.5 | 0.98 | 4.2e3 | 5e-11 | 7e-12 | 2e-12 |
| 100 | 0.1 | 0.02 | 84 | 1.3e-7 | 1.8e-8 | 5e-9 |
| 100 | 1 | 0.22 | 106 | 7.9e-8 | 1.1e-8 | 3.1e-9 |
| 100 | 2.5 | 0.56 | 188 | 2.5e-8 | 3.6e-9 | 1e-9 |

Reading the table:
- θ and the g_B* thresholds are unchanged: 0.169 / 0.96 / 2.55 / 4.45.
- The e-norm costs one to two decades of ‖F‖ tolerance, not the 72× of the multiplicative worst case. Where a⁽⁰⁾ ≈ a and B_Q is small, it is close to 72×. The real saving comes from a⁽⁰⁾ < a (it is a row norm), and a⁽⁰⁾ must come from ccert_.
- In the robust regime (k₀ ≥ 72, g_B ≤ 1), the worst-case caps are ~2e-9 to 1e-7. That is still ≥ the ASM_THEOREM §11 working target of 1e-9 and above the expected spectral residual of ~1e-10 (not measured).
- k₀ = 36 at the worst case (8.5e-11) would be BELOW the expected residual.
- Caveat: d values are the old INDICATIVE ones. The joint-𝒟 flag (d ≈ 39 at k₀=36 with the U√(FN/ν) term) makes the k₀=36 row even worse.

## 6. R-b path (ASM_THEOREM §10.4b supersedes §10.2)
Under R-b, Lemma P is FALSE (C_ω = ∞) and e is primary, so §3's C_ω route is unavailable there. The same additive structure holds with the direct e-row:
  e(v) ≤ a_e‖f‖ + g_B^e·b·‖q‖ + e(q),
where a_e = ‖P₀^e 𝒜⁻¹‖ and g_B^e = ‖P₀^e 𝒜⁻¹ P_b‖ (ASM_THM_EBLOCK's E, restricted to P). The term e(q) needs X_Q to carry e on its k=0 spatial tail. That is MISSING: the joint-𝒟 bound must be stated in a Q norm that includes e (or Ŵ-weighted sup).
Then B₀ᵉ ≤ B_P + B_Q + a_e + g_B^e b B_Q + e-row(𝒟⁻¹)·(1 + c B_P), and the Lip becomes the interior Lip 1 + θ_H L_q, so CLOSE is L·B²‖F‖ ≤ 1/2.

## 7. Status
| piece | status |
|---|---|
| N_e ≤ ‖·‖_X; Lip ≤ 1 in the CLOSE norm | PROVED |
| Additive e-bound B₀ᵉ ≤ B_P + B_Q + C_ω β₀; θ and g_B untouched | PROVED (§10.2 path) |
| Lift with ‖x̄‖_X including e | PROVED |
| Table §5 | formula evaluation; inputs INDICATIVE |
| a⁽⁰⁾, g_B⁽⁰⁾ (or a_e, g_B^e under R-b), e(x̄) | MISSING (ccert_/nk_ outputs) |
| e-row of 𝒟⁻¹ (R-b path) | MISSING |

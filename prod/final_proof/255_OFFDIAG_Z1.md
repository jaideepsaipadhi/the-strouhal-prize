# 255 — Off-diagonal Z1 of the tail block (Referee 248 (a)) and the b0_A / Γ₁ / loop / A_norm rerun with B_tail

Parameters: ν = 2/65 (PPL_NU = 0.03076923076923077), D ∈ [1.36, 1.47] (253 working interval; 1.3635 shown for reference), R₀ = 200, β = 13, e₀ := R₀^{−½} = 0.0707107 (248 units; r8c's eps0 = A·e₀), η_b ≈ 4.85–4.92, ramp width 3.
Inputs: 248 §1–4 + Referee 248 (a)–(d); 237 §1–2; 221 §2 (Lemma BX, (H5), steps 1–3); 236 §3 (E_max, skew exponent −117.135); A_ROUND4 l.1144, l.1362, l.1482 (loop scaling), l.1807 (M[f₀] terms).
Scripts:
- `re65/agrp_r8d.py` = copy of agrp_r8c.py + inputs `PPL_LNB_TAIL` (ln B_tail), `PPL_LNP` (ln P, default 2), `PPL_EMAX_SKEW` (default −117.135). It adds δ_skew = e^{lnP + E_max + 2 ln B_tail} to the coercivity defect (a_g + d2 → a_g + d2 + δ_skew) in `G1_` and `b0A`. That is exactly Lemma BX step 1 (221): **B enters r8c nowhere else**. arb, ≈ 4 s per config.
- scratchpad `a255/`: `blin255.py` (arb, B_lin(D)), `tg_1.36.py`, `tg_1.47.py` (248's tg248 with D changed; float, IND), `r8d_runs.txt` (all runs below).

Correction to 248 §1.2: 248 says "the b0_A formula (r8c `b0A()`) takes the boundary factor as an input". **It does not.** `b0A(g, a, T, CT)` has no η_b / C_mv / Mf / B argument (221 step 3). The only B-dependence of Γ₁, loop, b0_A, A_norm is δ_skew through a. The "input change" is therefore the δ_skew line, not a boundary factor.

## 1. Off-diagonal Z1. Status: **block-glued A† REJECTED (Z1_offdiag ~ 6e3); single-solution A† gives Z1_offdiag ≡ 0, with the three terms relocated — REDUCED**

### 1.1 Two readings of "M[f₀[x̄]] in A†'s tail block"
- **(A) Block-glued.** Solve the core problem (r8c chain, L²_w, operator L_c = OU + e^{−τ/2}T~ (the f_D-Gaussian part)) → k_c. Solve the tail problem on Ω_t = {x ≥ R₀, |η| ≥ η_b} with L = OU + e^{−τ/2}M[f₀[x̄]] and data k_c → k_t. Glue: k = ψk_c + (1−ψ)k_t, ψ the cos² cut with plateau |η| ≤ η_b, ramp [η_b, η_b+3] (the cut of C_mv, 248 §4.1).
- **(B) Single solution.** A† := L^{−1} on the full line in the chain's L²_w norm (core chain + Neumann for M_r := M[f₀] − T~-part). T_G is then an **a-priori decay estimate for that same k** on Ω_t, with boundary data k|_{|η|=η_b} and k|_{x=R₀}. No gluing.

### 1.2 Reading (A): the three referee terms, bounded
With e := k_t − k_c on Ω_t: L e = −e^{−τ/2}(M[f₀] − T~)k_c, with zero data on ∂Ω_t. Then
DF(x̄)k − r = **[L, ψ]e** (terms (a), (b)) + ψ·e^{−τ/2}(M[f₀] − T~)k_c (core-diagonal, §1.3) + boundary term (c).

| term | formula | constant (η_b = 4.9, row E, D = 1.3635) | status |
|---|---|---|---|
| (a) core↔tail coupling of M[f₀] across η_b | source of e: N_e ≤ e₀(F₀+F₁)·sup_{Ω_t}\|k_c\| + κ_d·sup\|∂_ηk_c\| + e₀F₀ sup\|∂_τk_c\|; sup_{Ω_t}\|k_c\| ≤ c_f·Γ·e^{−η_b²/8}·N | e₀(F₀+F₁)·c_f·Γ·e^{−3.00} = 0.0707·4.19·0.941·1.70·0.0497 = **0.0237 N** (+ drift and ∂_τ parts, rows OPEN) | IND |
| — size of e | T_G with zero data: \|e\| ≤ B_tail·N_e·e^{−βd} | ≤ 1.32e4·0.0237 = **313·N·e^{−βd}** | IND |
| (b) commutator [L, ψ] on the ramp | −2ψ′∂_ηe − ψ″e − (η/2 + e^{−τ/2}b)ψ′e; f₀∂_τ and −f₀ commute with ψ(η) | coefficient ≤ 2·(π/6)·(C_g/ρ) + (π²/18) + (η/2+κ_d)(π/6) ≤ 61.4 + 0.55 + 2.15 = **64.1** (C_g/ρ = 58.6, 248 §4.2) | IND (C_g heat model) |
| — L²_w mass of the ramp against the barrier | J = ∫_{η_b}^{η_b+3} w·e^{−2βd(R₀,η)}dη, w = e^{η²/4} (|η| ≤ 6), ∝\|η\|^{6.8} beyond | √J = **0.125** (without the barrier: 223) | float |
| (c) boundary datum at \|η\| = η_b from the core | k_t = k_c there; enters K₀ = e^{0.2η_b²}C_mv·m_core, i.e. **already inside B_tail** (no Z1) | 0 | structural |
| **Z1_offdiag (A)** | Γ₁·64.1·313·√J | **≈ 2.44·64.1·313·0.125 ≈ 6.1e3** | IND |

- Reading (A) is **not viable**: the off-diagonal Z1 is ~6e3 ≫ 1. The dominant factor is B_tail (1.3e4) times the gradient commutator (C_g/ρ).
- Even with B_tail replaced by B_lin, or with a gentler ramp, it stays ≫ 1. This is the same obstruction as 248 §1.1 (B·e₀‖M‖ ≫ 1), relocated from the diagonal to the interface.
- **Verdict (A): REJECTED.** Referee 248 (a) is correct that "Z1 = 0 by construction" fails for the glued block form.

### 1.3 Reading (B): single solution — the three terms vanish, costs relocate
In (B) there is one function k = L^{−1}r. Off-diagonal blocks do not exist, so **Z1_offdiag ≡ 0 exactly**. The three referee items become:

| referee item | where it goes in (B) | size | status |
|---|---|---|---|
| (a) core↔tail M[f₀] coupling | part of the **core-diagonal** Neumann: Z1_Mr = ‖L_c^{−1}e^{−τ/2}M_r‖_w ≤ e₀[(F₀^r + F₁^r)Γ + B₀^r Γ_g + F₀^r·C_∂τ], with M_r = M[f₀] − (T~-part = f_D Gaussian) | planning with **total** 248 row-E rows (not f_r rows, so NOT a bound): 0.0707·(4.19·1.70 + 1.334·4.05) = **0.886** + ∂_τ part; f_r rows smaller (f_D ≈ A carries most of F₀) | **REDUCED**: rows F₀^r, F₁^r, B₀^r OPEN; C_∂τ (‖∂_τk‖ ≤ C_∂τ N in L²_w) not in r8c — OPEN |
| (b) cut-off commutator with the drift b∂_η | enters only the mean-value lemma giving k(η_b) from ‖k‖_w: C_mv → C_mv′ = (1.7085418 + (8π)^{−¼}(4/3)·sup_{[L,L+3]}(η/2 + κ_d)\|ψ′\|)·e^{1.25} | see table below: Δln B_tail = **+0.011 (E)**, +0.17 (R floor) | formula PROVED (same Duhamel step as the OU commutator); values float/IND |
| (b′) κ = 1 + e^{−τ/2}f₀ on ∂_τ inside the mean-value window | κ is (τ,η)-dependent, so it is not a time change. The (1−κ)∂_τk source needs C_∂τ or a variable-coefficient mean-value lemma | provisional (frozen-κ) factor (1+ε_f)/(1−ε_f) = 1.48 (E), i.e. Δln B ≤ 0.39 | **OPEN** (not proved) |
| (c) boundary data at \|η\| = η_b | K₀ = e^{0.2η_b²}C_mv′·m_core in T_G: inside B_tail | 0 in Z1 | CLOSED (structural) |

C_mv′ (η_b = 4.9, float, 3·10⁵-point sup; C_mv at κ_d = 0 reproduces 248's 9.4840):

| cut | κ_d = 0 | κ_d = 0.0943 (E, D 1.3635) | 0.1017 (E, D 1.47) | 1.64 (R floor) |
|---|---|---|---|---|
| cos² (248, used) | 9.4839 | **9.5855** | 9.5935 | 11.256 |
| smootherstep (C² convention) | 10.149 | 10.270 | 10.280 | 12.270 |

- The C² convention concerns the frozen-ring χ. This η-cut ψ stays cos², and C_mv's 1.7085 heat-Duhamel term is shape-specific. With the smootherstep ψ, the 1.7085 must be recomputed. Not done: not needed with cos².
- **Net (B):** Z1_offdiag = 0. B_tail picks up ×C_mv′/C_mv = 1.011 (E); (b′) is OPEN.
- The real cost is a **core-diagonal Z1_Mr** that 248 §1.1 set to 0. That is wrong in (B) too: in the core, M_r is not in T_G's domain. Its planning size of 0.89 (all-f₀ rows) is large. Adding it to the chain's existing Z1 is the binding question.
- **Adopted: reading (B).** Z1_total gains Z1_Mr (REDUCED, rows OPEN) and not a ~6e3 off-diagonal.

## 2. Rerun of Γ₁, b0_A, A_norm, loop with B_tail. Status: **CLOSED (arb, r8d) for ln B_tail ≤ 34.08 at both ends of D; loop by scaling, CLOSED-given-0.80 premise**

### 2.1 B_tail at the D ends

| D | ln B_lin (arb, η_b 4.85) | ln(3.40·B_lin) (referee factor) | ln B_TG row E, F rows ∝ D (float) | κ_d |
|---|---|---|---|---|
| 1.36 | 8.2634 | 9.487 | 9.487 (η_b 4.90, G 0.767) | 0.0941 |
| 1.3635 | 8.2641 | 9.488 | 9.49 (248) | 0.0943 |
| 1.47 | 8.2837 | 9.508 | **9.620** (η_b 4.92, G 0.847) | 0.1017 |

- F₀, F₁, B₀ ∝ D is a planning assumption: the rows are orbit data, so it is not a bound.
- Add Δ = +0.011 (C_mv′, §1.3). The planning value is ln B_tail ≤ 9.64. Route-R floor: 34.08 (+0.17).

### 2.2 agrp_r8d.py, config λ₀ = 0.95, R = 6 (FINAL), transferred constants

Run command: `OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=<D> PPL_LNB_TAIL=<lnB> python3 re65/agrp_r8d.py 0.95 6`

| D | ln B_tail | δ_skew | eps0 C_T | a_g | Γ | Γ_g | **Γ₁** | Gw | n0 | n1 | m2 | **b0_A** | Z2_00 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.36 | 0 / 9.49 / 34.08 | 1e-50 / 1.7e-42 / 4.0e-21 | 0.4147 | 0.5652 | 1.6994 | 4.0434 | **2.4279** | 2.671 | 3.756 | 5.911 | 12.513 | **18.515** | 2.466 |
| 1.3635 | 0 / 9.49 / 34.08 | same | 0.4158 | 0.5673 | 1.7019 | 4.0540 | **2.4399** | 2.683 | 3.776 | 5.946 | 12.614 | **18.642** | 2.483 |
| 1.47 | 0 / 9.49 / 34.08 | same | 0.4483 | 0.6336 | 1.7819 | 4.3868 | **2.8900** | 3.133 | 4.533 | 7.266 | 16.581 | **23.524** | 3.133 |
| any | 57.76 | 1.47 | — | — | — | — | **FAIL** | (b0A output garbage: a ≥ 1, no guard) | | | | | |

- Untransferred (H) rows: Γ₁ 2.3185 / 2.3290 / 2.7161; b0_A 17.021 / 17.127 / 21.134.
- **B_tail changes nothing to 4 digits for ln B_tail ≤ 34.08** (δ_skew ≤ 4e-21). The referee's "×3.40 rescale" of Γ₁ and b0_A is **not** a multiplicative rescale. B enters through e^{2 ln B}·e^{−117}, and a factor 3.40 moves δ_skew from 1e-50 to 1e-49.
- **Failure threshold:** a_g + d2 + δ_skew < 1 ⇔ ln B_tail < ½(ln(1 − 0.6336 − 0.006) − 2 + 117.135) = **57.05** (D = 1.47); 57.09 (1.3635). This is consistent with 57.76 (√2 cell, P = 1).
- **D dependence dominates:** D = 1.47 raises Γ₁ by 18% and b0_A by 26% over D = 1.3635, through eps0 = A e₀ with A ∝ D.
- A_norm constants (n0, n1, m2) are listed; they are the b0A components.
- **Loop:** by A_ROUND4 l.1482 scaling (each loop coefficient linear in A-norm constants), loop(D) ≤ 0.80·max ratio vs the D = 1.3635 reference. The ratios are Γ₁ 1.184, n1 1.222, m2 1.315, b0_A 1.262.
  - With the loop at 0.705 (199 r8b, D = 1.3635), **loop(1.47) ≤ 0.705·1.315 = 0.927 < 1**, inflation 13.7. With the 0.80 premise: 0.80·1.315 = 1.05, **FAILS**.
  - At D = 1.36: ratios ≤ 1 (0.992–0.995), loop ≤ 0.705.
  - The loop scaling ratio uses the max ratio. It is not recomputed by r8b. Status: **REDUCED**; the loop needs an r8b rerun at D = 1.47 (light, < 1 min).

## Summary

| item | result | status |
|---|---|---|
| 248's "b0A takes the boundary factor" | false: B enters r8c only via δ_skew in a | correction |
| Z1_offdiag, block-glued A† | (a) N_e 0.0237N, e ≤ 313N e^{−βd}; (b) commutator coefficient 64.1; ramp √J 0.125; (c) in B_tail. Total ≈ **6.1e3** | IND; reading **REJECTED** |
| Z1_offdiag, single-solution A† | **≡ 0**; (b) → C_mv′ 9.586 (Δln B +0.011; R +0.17); (c) → K₀ in B_tail; (a) → core-diagonal Z1_Mr = e₀[(F₀^r+F₁^r)Γ + B₀^rΓ_g + F₀^rC_∂τ], planning 0.89 with all-f₀ rows | **REDUCED**: f_r rows, C_∂τ, variable-κ mean-value lemma (b′) OPEN |
| B_tail(D) | ln 9.49 (1.36) – 9.62 (1.47) planning; 34.1 R floor | IND |
| Γ₁ / b0_A with B_tail | 2.428 / 18.52 (D 1.36); 2.890 / 23.52 (D 1.47); B-invariant for ln B ≤ 34; FAIL at ln B ≥ 57.05 | **CLOSED (arb, r8d)** given r8c's inputs |
| loop, A_norm | n0/n1/m2 listed; loop(1.47) ≤ 0.93 (from 0.705) but > 1 from the 0.80 premise | **REDUCED** (r8b rerun at D = 1.47) |

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 253/254/255/256
- R1 **B via δ_skew only: VERIFIED.** diff agrp_r8c/agrp_r8d = only l.12–13 and l.274–276 (d2 += e^{lnP+Emax+2lnB}); r8c contains no C_mv/η_b/Mf/B. Rerun D 1.47 (0.95, 6): Γ₁ 2.8900, b0_A 23.524, δ_skew 1.7e-42 ✓; ln B 57.0 → δ_skew 0.321 ✓ (threshold 57.05 consistent). Correction to 248 accepted. Caveat: Emax −117.135 is an input, not recomputed at D 1.47 (253 says skew exponent D-independent — fine if that's the same quantity).
- R2 **Loop by scaling: REFUTED.** Direct run (253 sweep2, arb206, consistent inputs) at **(0.95, 6), D 1.47: loop 1.1503** (1.3635: 0.7068). The "max ratio" scaling 0.705·1.315 = 0.927 is invalid: the loop is superlinear (products of n₀, LkJ, m₂, a; 253 §3.2). Also this doc's FINAL is (0.95, 6) while 253's is (0.98, 6) — reconcile. With 253's (0.98, 6) it is 1.12; neither closes. **Only 253's (0.98, 7), 0.941, stands.** Withdraw the "loop(1.47) ≤ 0.93" row; status FAILS at R 6.
- R3 **Reading (B): structurally legitimate, not a gain.** A single inverse has no off-diagonal block, so Z1_offdiag ≡ 0 is a tautology; the question is whether the full-line core Neumann converges. Z1_Mr planning 0.886 (at D 1.3635, Γ 1.70, Γ_g 4.05) ×D-scaling (Γ_g 4.39 at 1.47) ≈ **0.95+ before the ∂_τ term**, added to the existing chain Z1. Then 1/(1−Z1) ≳ 20 multiplies b0 and the loop inputs → very likely fatal. Adoption is fine as bookkeeping; the doc must say Z1_Mr < 1 − Z1_chain is **unshown and probably false with all-f₀ rows**; f_r rows are the whole question. Status REDUCED is correct but under-flagged.
- R4 T_G applied to the same k on Ω_t: needs k's trace at |η| = η_b controlled by ‖k‖_w (C_mv′) — OK; (b′) variable κ OPEN as stated.
Verdict: §2.2 table CLOSED (arb) ✓; §2 loop row wrong → FAILS at (0.95/0.98, 6); §1 (B) REDUCED with a likely-binding Z1_Mr.

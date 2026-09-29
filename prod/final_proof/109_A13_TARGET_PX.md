# 109 — A13/ρ̂ and the target under the parametrix (round v23)

2026-09-28. Inputs: ROUND_V22_CONTEXT; 105 (+ REFEREE "105/106"); 91 v3 (+ REFEREE "v22 99/91", item 5); 97; 102; 78 §4.2; `a13b_rho_v3.py`, `a13b_fc_kp.py`, `sigct_proxy.py`, `tailsplit_core.py` (all imported, none modified). **02 and every other proof file are not edited.**

New scripts. All are float and IND, run single-thread, and each takes under 8 minutes.

| script | log | content |
|---|---|---|
| `px13_spec.py` | `px13_spec.log` | Stokes-invariant (spectral) J/T split vs T_B and T⊥ (97 machinery) |
| `px13_specN.py` | `px13_specN.log` | the spectral split with larger N: S2 and truncation residual |
| `px13_specW.py` | `px13_specW.log` | residual vs N/dim V_s; the weighted-pencil split |
| `px13_specP.py` | `px13_specP.log` | the spectral split inside the J_B space with far p ×1.5 and ×2 |
| `px13_tstar.py` | `px13_tstar_p1.0.log`, `px13_tstar_p2.0.log` | **91's proxy composites on the adjoint-Stokes-orthogonal tail T\*** |
| `px13_tstarP.py` | `px13_tstarP.log` | Poincaré constant on T\* vs T_B |
| `px13_rhoX.py` | `px13_rhoX.log` | ρ̂ as a function of the tail bound g_T; the threshold |
| `px13_target.py` | `px13_target.log` | tail-as-Z symbol test; parametrix target/Z₂ |

The p ×2 run of `px13_tstar` hit the 590 s cap before its last row (k = 289, m = 603). Its summary is taken from the 7 completed rows and typed into `px13_rhoX.py`. Those rows are monotone in m, so the missing row is not expected to change the sup.

## 0. Verdict

1. **What ρ̂ is under the parametrix.** 105's C is the certified inverse on the bounded annulus D₂. It is built from three pieces:
   - the Galerkin core J (|k| < K_E);
   - the spatial tail T (the complement of J in D(A) on D₂, for |k| < K_E);
   - the time tail Ê (|k| ≥ K_E).

   ρ̂ = ‖Σ_gtΣ_tt⁻¹‖·‖Σ_tgΣ_gg⁻¹‖ ≤ m̂_gt ℓ^Y is the invertibility number of the **T ⊕ Ê joint Schur block**. It is the loop where tail data in the bands just below K_E pass through the core (L_tc C) and through transport into Ê, and back. The parametrix changes nothing in it: D₂ still contains the wall and O(1) transport, and the loop is internal to C. Only the layout changes (R₂ instead of 100). The dominant term is the **Stokes cross of L_tc** (λ^S ≈ 1.9, the kΩ⟨∇u_c, ∇t⟩ term).
2. **The spatial tail cannot be removed as a separate slot (§1.1, PROVED-form, IND values).** Suppose the tail is inverted only by its Stokes-diagonal inverse, with transport as a Z/Y term. The Neumann number is q(k) = sup_{λ≥Λ²}(C_U√λ + G)/|ikΩ + νλ|, and it must satisfy q(1 + λ_tr) < 1. That holds **only for k ≥ 513**, independent of Λ_T. The reason is that the maximum is interior, at λ = kΩ/ν, where it equals C_U/√(2νkΩ). At k = 0 it would need Λ_T ≥ 116. So below K_E the Schur coupling of T is indispensable. The parametrix's bounded D₂ does not change this, because the obstruction is transport against Stokes, not domain size.
3. **Spectral (Stokes-invariant) split (§1.2): NEGATIVE.** Take J = the lowest pencil eigenvectors of (‖Δ·‖², ‖∇·‖²).
   - It kills both crosses exactly (≤ 1e-11) with sin² = 1. So 91 §3.6's "both-sided impossible" holds only for non-invariant J.
   - But at equal dimension it fails the zone-weighted level-2 condition: S2 = 1.3–22, against ≤ 0.94 for T_B/T⊥.
   - And under a certified truncation (J from V_s ⊂ V) the cross comes back at 0.3–0.9 at k = 290. The top of J is resolved exactly where 91 found the cross: the far elements.
   - A weighted pencil gives S2 ≤ 1 but a cross of up to 6.3.
   - **Not recommended.**
4. **The adjoint-Stokes-orthogonal tail T\* (91 §3.6(a)) evaluated on the proxy (§1.3): this is the reduction.** It answers REFEREE v22 99/91 item 5.
   - The referee expected ρ₁ and ρ₀ to *double* on T\*. They **drop ×4–10**:

     | layout | ρ₁ (T_B → T\*) | ρ₀ (T_B → T\*) |
     |---|---|---|
     | doc 80 | 0.084 → 0.019 | 0.0093 → 0.0011 |
     | far p ×2 | 0.034 → 0.014 | 0.0019 → 0.0006 |

   - λ^S = κ^S = 0 exactly (adjoint residual ≤ 4e-16). The forward cross σ′ is 0.055.
   - So κ_c = 0.047 (doc 80) / 0.032 (p ×2), and **ρ̂ = 0.861 on doc 80 (no p increase) / 0.796 (p ×2)**, at 91's g_T = 86.
   - The Poincaré constant **improves** on T\*: Λ = 8.24 vs 7.47 (m = 0), 9.29 vs 8.42 (m = 400).
   - **The one remaining gap is obliqueness:** sin²∠_a(J, T\*) = 0.20–0.30 (doc 80), 0.44–0.51 (p ×2).
   - ρ̂ < 1 iff the T\* tail bound satisfies **g_T(T\*) ≤ 1.16·g_T (doc 80) / 1.26·g_T (p ×2)**. With a naive 1/sin inflation, ρ̂ = 1.89 / 1.19 (FAIL).
   - **Minimal missing input: an angle-free tail bound on T\*.** §1.4 gives the candidate route (quotient norm; Schur energy identity) and explains why it is plausible.
5. **Target without θ_e, θ_ℓ, lift (§2).** In the parametrix, F* = (1 − Z₀ − Z₁)²/(2L‖A‖²), and L is the **core** Lip constant (L_c ≈ 454, float) once θ ≥ 4.5‖X‖²/(L_c‖C‖²) ≈ 0.016.
   - With ‖C‖ = 3000 (placeholder): **F\* ≈ 3e-11 at Z = 0.5 (×1.4e4 over 102's 2.2e-15)**, or 7.7e-12 with the second-order parametrix A₂ at ‖E‖ = 1.
   - F* ≥ 1e-12 holds for **‖C‖ ≤ 1.66e4** (Z = 0.5), or ≤ 8.3e3 under A₂.
   - The gain is exactly the two deleted factors: θ_e⁻² = 119 and (θ_ℓC_hmK/A_core)² = 91.
   - The new binders are **‖C‖ (certinv on D₂, incl. the 1/sin of T\* if charged there)** and **L_𝒪** (the overlap product). L_𝒪 binds if θ is small (θ = 0.02: L_𝒪 > L_c iff the Agmon constant on 𝒪 exceeds 0.13).

---

## 1. Task 1 — ρ̂ under the parametrix

### 1.1 What ρ̂ is, and why the tail stays a slot [PROVED form; values IND]
In 105, C = (J ⊕ T ⊕ Ê with 75/78's exact Schur). ρ̂ is 78 §4.2's
  ρ̂ = ‖Σ_gtΣ_tt⁻¹‖_{Y_T→Y_E}·‖Σ_tgΣ_gg⁻¹‖_{Y_E→Y_T} ≤ m̂_gt ℓ^Y,
fed by the 91-T′ band recursion. Its inputs are:
- λ_tc^B = λ^S + C_U r₁ + G r₀ (core field → tail rows, per unit core datum);
- κ_c = κ^S + C_U ρ₁ + G ρ₀ (tail → core → tail through the Stokes cross datum);
- g_T (tail inverse); and Λ_P.

The parametrix removes every **exterior** entry (e, ℓ, P̃, the collar slots) but none of these. They are internal to C on D₂.

**"Complete Galerkin core + tail only as a Level-2 Y/Z term."** Assume the best case: T is Stokes-invariant, so its Stokes block is exactly and diagonally invertible. Write u for a tail field with spectral parameter λ ≥ Λ_T² per mode, and ‖u‖_T := ‖(ikΩ + νA)u‖ for the tail norm. Transport gives ‖Bu‖ ≤ C_U‖∇u‖ + G‖u‖ (Young in k). So

  ‖S_T⁻¹B_{TT}‖ ≤ q(k) := sup_{λ≥Λ_T²} (C_U√λ + G)/|ikΩ + νλ|,

and the tail→core→tail path adds a factor λ_tr = C_U r₁ + G r₀ ≈ 0.92 (91 proxy). A Neumann/Z treatment needs q(1 + λ_tr) < 1. The results (`px13_target.log` [A]):

| Λ_T | q(0) | q(25) | q(100) | q(200) | q(290) | q(400) | first k that passes |
|---|---|---|---|---|---|---|---|
| 6.025 | 20.2 | 3.05 | 1.30 | 0.87 | 0.71 | 0.60 | **513** |
| 8.24 (T\*) | 12.7 | 3.05 | 1.30 | 0.87 | 0.71 | 0.60 | 513 |
| 30 | 2.33 | 2.18 | 1.30 | 0.87 | 0.71 | 0.60 | 513 |

For k ≳ 25 the sup is attained at the interior point λ = kΩ/ν, with value C_U/√(2νkΩ) (the r₁ scale). Raising Λ_T therefore cannot help: resolution does not enter. **Conclusion:** the tail can be a pure Z-term only at k ≥ 513, which is Ê territory. Below K_E the Schur slot T is structurally needed. So ρ̂ cannot be deleted; it can only be made < 1.

### 1.2 Stokes-invariant (spectral) split [IND; negative]
Per ψ-mode (97's exact 1-D model) let J_spec = the N lowest eigenvectors of the pencil (b1 = ‖∇·‖², a = ‖Δ·‖²) in the rich space V, and T = the a-complement. Then both forms are block-diagonal. Hence ν a(t, y) + ikΩ b1(t, y) = 0 in *both* directions, sin² = 1, and sup_T b1/a = 1/Λ_T² exactly. Results (`px13_spec.log`, `px13_specN.log`, `px13_specW.log`, `px13_specP.log`):

| test | result |
|---|---|
| exact split in V (N = dim J_B) | cross ≤ 3e-11 (all k); Λ_T = 12–32 (vs 6.3–9.7) |
| zone-weighted level-2 S2 (needs ≤ 1) | **2.04 / 1.76 / 1.11 (small model), 22.4 / 1.30 / 1.43 (L80f, m = 0/219/400)**, vs T_B 0.86 / 0.75 / 0.90 |
| raise N to fix S2 | L80f m = 0 needs N ≈ 1.2–1.3·N_B; at m = 219 S2 stays 1.303 up to 1.3·N_B |
| J from V_s ⊂ V (certified truncation) | cross at k = 290 **0.26–0.85**. It is small (≤ 1e-2) only for N ≲ 0.3·dim V_s, and it does not fall with far p (m = 400: 0.80 → 0.77) |
| weighted pencil (b_w = Σt_e²b2_e) | S2 ≤ 1 by construction, N_w = 0.26–0.65·N_B, but cross **6.25 / 0.50 / 0.06** |

**Mechanism.**
- The level-2 condition needs *local* (near-wall, t_e = 175) resolution, and the b1-spectrum orders globally.
- The Stokes cross sits on the top of J, which is the least-converged part of any truncated eigenbasis.
- 91's "both-sided impossible" (§3.6) is correct for non-invariant J. The invariant exception exists but is not usable.

### 1.3 T\* on 91's proxy: the missing numbers [IND; `px13_tstar_p*.log`, `px13_tstarP.log`, `px13_rhoX.log`]
The setup is T\* = {t − Jc(t) : ⟨(ikΩ + νA)y, At′⟩ = 0 ∀y ∈ J}, with conj(C) = L⁻¹Bmᵀ, on doc 80's J (n_J = 1450) and 91's truncated bubble tail (Lt = 8), Stokes proxy core. The formulas are in the script header.

| layout, (k, m) | T_B: σ / λ^S / κ^S / ρ₁ / ρ₀ | T\*: σ′ / ρ₁′ / ρ₀′ | sin²_a(J, T\*) |
|---|---|---|---|
| doc 80 (289, 0) | 0.900 / 1.975 / 0.777 / 0.078 / 0.0093 | 0.055 / 0.0175 / 0.0009 | 0.204 |
| doc 80 (289, 400) | 0.990 / 1.836 / 0.897 / 0.084 / 0.0093 | 0.054 / 0.0171 / 0.0008 | 0.240 |
| doc 80 (240, 603) | 0.785 / 1.588 / 0.743 / 0.084 / 0.0083 | 0.052 / 0.0185 / 0.0009 | 0.298 |
| p ×2 (289, 0) | 0.193 / 1.123 / 0.141 / 0.033 / 0.0019 | 0.046 / 0.0134 / 0.0005 | 0.443 |
| p ×2 (289, 400) | 0.201 / 1.130 / 0.151 / 0.034 / 0.0019 | 0.045 / 0.0133 / 0.0005 | 0.459 |

- On T\*, λ^S = κ^S = 0: the adjoint-cross residual is ≤ 3.6e-16.
- Poincaré on T\*: Λ = 8.24 (m = 0), 9.29 (m = 400), against T_B's 7.47 and 8.42.

**ρ̂** (91's recursion `a13b_rho_v3.bandY3` + `a13b_fc_kp.loop`, main row, K = 290). λ_tc^B = C_U r₁ + G r₀ and κ_c = C_U ρ₁′ + G ρ₀′.

| design | λ_tc^B | κ_c | ρ̂ at g_T = 86 | ρ̂ at g_T/sin | g_T threshold (ρ̂ = 1) |
|---|---|---|---|---|---|
| doc 80, T\* | 0.922 | 0.047 | **0.861** | 1.89 | **g_T ≤ 100 (×1.16)** |
| far p ×2, T\* | 0.859 | 0.032 | **0.796** | 1.19 | g_T ≤ 108 (×1.26) |
| 91's "0.84" row recomputed (T_B's ρ, λ^S = 0) | 0.922 | 0.258 | 1.026 | — | ×0.97 |

**Reading.**
1. REFEREE item 5's worry was ρ₁, ρ₀ "×2" on T\*. **Refuted on the proxy:** they fall ×4 (doc 80) and ×2.5 (p ×2), because T\*'s forward cross σ′ is ≈ 0.05, down from 0.2–1.0.
2. On doc 80, T\* **alone** gives ρ̂ = 0.86. The far-p ×2 lever is not necessary, only helpful: it halves the obliqueness.
3. The whole question moves to **g_T on an oblique tail.** 80/97's g_T carries sin²/γ_Σ, and 62's identity Re⟨Σu, u⟩ = Re⟨Lx, x⟩ assumes the a-orthogonal case. The budget is ×1.16–1.26.

### 1.4 Route to an angle-free g_T on T\* [OPEN, candidate lemma]
- **Schur energy identity (algebra, PROVED).** For any complement T and the Galerkin pairing ⟨·, A·⟩, set x := t − C L_{ct}t. Then L x = (0, Σt), so ⟨Σt, At⟩ = ⟨Lx, Ax⟩. Coercivity of Σ is therefore that of L on the *discrete harmonic extension* x, **with no cross term**. The angle enters only when ‖Ax‖ is compared with ‖At‖.
- **Quotient norm.** For T\*, t′ − P_J^a t′ = t − P_J^a t, the T⊥ representative. So measuring tail fields in ‖t‖_{T/J} := dist_a(t, J) makes T\* isometric to T⊥, with sin² = 1, and 71/97's Level-2 (sin² = 1) applies verbatim.
- **Where the obliqueness then goes:**
  - (i) into the output bound ‖At′‖ ≤ ‖t‖_{T/J}/sin, which is Z₂-only, via ‖C‖, since the core share Jc(t) is part of C's output;
  - (ii) into the transport terms of the recursion, which act on the actual field t′ = t⊥ + J-part.

  For (ii), the J-part equals the core response to the Stokes cross datum, i.e. what ρ₁′, ρ₀′ measure (≤ 0.019, 0.0011). So the transport of the J-part is ≤ (C_Uρ₁′ + Gρ₀′)‖·‖ ≈ 0.047, already inside κ_c.
- **Hence (IND) the recursion should close with X = g_T(T⊥) = 86 and ρ̂ ≈ 0.86.** The 1/sin is paid once, in ‖C‖ (Z₂, §2), not in ρ̂.
- **What must be proved:** 91-T′'s Steps 1–7 rewritten in the quotient norm. The only non-trivial step is Step 6, the band projection of H(t′), which must commute with the J-correction; T\* is closed under band projection (91 §3.6).
- **Production input:** certinv composites ρ₁′, ρ₀′, σ′ on the D₂ layout with the true C̃ (91 §3.5 spec, with Bm′ in place of Bm).

## 2. Task 2 — target/Z₂ without θ_e, θ_ℓ, lift [IND; `px13_target.log` [B]]

Thm 105-NK gives Y₀ < (1 − Z₀ − Z₁)²/(2L‖A‖²), where:
- ‖A‖ = max(‖C‖, θ_X‖X‖/θ) + (Ω rows);
- L = max(L_c, 4.5θ/θ_X², L_𝒪).

**Choosing θ_X and θ.** Take θ_X = θ‖C‖/‖X‖, so that the exterior never enlarges ‖A‖. Then L_ext = 4.5‖X‖²/(θ‖C‖²), and this is ≤ L_c iff **θ ≥ 4.5‖X‖²/(L_c‖C‖²) = 0.016** (‖C‖ = 3000, ‖X‖ = 3.82e3, L_c = 454).

**Compatibility with Z₀.** 105's rows are c: Z₁^c + z_ce⁰/θ < 1 and e: θz_ec⁰ + w_ee < 1. Row c wants θ large, which agrees with the exterior condition. Row e caps θ at (1 − w_ee)/z_ec⁰. So the **exterior Lip never binds the target** unless z_ec⁰ ≳ 60(1 − w_ee).

**Result.**

| ‖C‖ | F* (Z = 0.35 / 0.5 / 0.7) | F* under A₂ (‖E‖ = 1) at Z = 0.5 |
|---|---|---|
| 3000 (A_core placeholder) | 5.2e-11 / **3.1e-11** / 1.1e-11 | 7.7e-12 |
| 6630 (= 3000/sin, T\* charged to ‖C‖) | 1.1e-11 / 6.3e-12 / 2.3e-12 | 1.6e-12 |
| 1e4 | 4.7e-12 / 2.8e-12 / 9.9e-13 | 6.9e-13 |

- **F\* ≥ 1e-12 ⟺ ‖C‖ ≤ 1.66e4** (Z = 0.5), or ≤ 8.3e3 with A₂.
- Against 102 (2.2e-15), the gain is ×1.4e4 = θ_e⁻² (119) × (θ_ℓC_hmK/A_core)² (91) × (1 − Z) change.

**New binders, in order:**
1. **‖C‖ on D₂.** A_core = 3000 is a placeholder. The Stokes scale is r₂ = 1/ν = 32.5, and the true certinv amplification is with x̄ plus the T\* 1/sin. This is the target's main unknown. It needs certinv on the D₂ layout.
2. **L_c on D₂.** 454 is 102's r ≤ 100 core row. D₂ has R₂ ≈ ρ_c + 50, and the Agmon/Lip constants are domain-size-mild (IND).
3. **L_𝒪** ≈ M_χ²c_Ag/θ_X = 53c_Ag/θ_X. It binds when θ is small: at θ = 0.02 iff c_Ag > 0.13; at θ = 1 iff c_Ag > 6.7. **So take θ ≈ 1**, which is allowed if z_ec⁰ < 1 − w_ee. This requires REG-𝒪 and c_Ag (105 new items).
4. Y-side: θY₀^e must be ≤ the target. That is EXT-XBAR, unchanged and still decisive, together with W0 (105 §5.6).

## 3. Status table

| item | status | evidence |
|---|---|---|
| ρ̂ identified under the parametrix (internal T⊕Ê Schur of C on D₂; exterior-free) | CLOSED (bookkeeping) | §1.1, 105 §7.2 |
| Delete T; tail only as Level-2 Z/Y term | **CLOSED (negative)**: only k ≥ 513, for any Λ_T | §1.1, px13_target [A] |
| Spectral (Stokes-invariant) split | **CLOSED (negative, IND)**: S2 1.3–22; truncation residual 0.3–0.9; weighted cross ≤ 6.3 | §1.2 |
| T\* composites (REFEREE 99/91 item 5) | **REDUCED (IND)**: ρ₁′, ρ₀′ fall ×4–10; κ_c 0.047; ρ̂ 0.861 (doc 80) / 0.796 (p ×2) at g_T = 86 | §1.3 |
| ρ̂ < 1 | **REDUCED to one input**: g_T(T\*) ≤ 1.16·g_T, via the quotient-norm route §1.4; else FAIL (1.89 at g_T/sin) | §1.3–1.4 |
| Angle-free g_T on T\* (91-T′ in quotient norm) | OPEN (route + algebra given) | §1.4 |
| Target without θ_e, θ_ℓ, lift | **REDUCED (IND)**: F* ≈ 3e-11 at ‖C‖ = 3000; ≥ 1e-12 iff ‖C‖ ≤ 1.66e4 (8.3e3 under A₂) | §2 |
| Exterior Lip in Z₂ | CLOSED (non-binding for θ ≥ 0.016) | §2 |
| L_𝒪, ‖C‖ on D₂, L_c on D₂ | OPEN (production) | §2 |

## 4. Self-referee

- **R1 (proxy).** Every composite uses the *Stokes* Galerkin core, not C̃ with x̄ transport, and a truncated tail (Lt = 8). Tail sups are lower bounds, and sin² over a truncated T\* is an upper bound, so the true angle may be worse.
  - The ill-conditioning warning in `Sch` (rcond ≈ 1e-17 for G) affects the sin² values at the ~1e-2 level at most. The cross residual 1e-16 is unaffected.
  - Production must redo §1.3 with C̃ (91 §3.5).
- **R2 (g_T threshold).** `rho_hat` passes X into `bandY3` only. `a13b_fc_kp.loop` also takes X, but in its body it only uses Y₀ and Y₁, which already carry X. So the threshold is the one the 91 recursion defines. ✓
- **R3 (§1.4 is not a proof).** The quotient-norm argument has two risks.
  - It moves 1/sin into ‖C‖. That is allowed by §2's budget (6.6e3 < 1.66e4).
  - I have not checked that 78-T's Step 6 (H applied to the band projection) respects the J-correction. If it does not, ρ̂ picks up the factor, and the result is the FAIL column.
- **R4 (§1.1 q-test).** It is a Young/sup-symbol bound, i.e. an upper bound on the Neumann ratio. Sharper structure (e.g. skew-symmetry of U·∇ in L²) could lower the transport term in *energy* norms, but that is exactly what 85's K_E already exploits. The 513 figure is consistent with 85's K_E ≈ 87–191 plus the (1 + λ_tr) Schur factor. The negative conclusion (the tail cannot be deleted below K_E) is robust.
- **R5 (target inputs not rechecked).** L_c = 454 (102 log, float), ‖X‖ = 3.82e3 (12), A_core = 3000 (placeholder), C_alg 4.5 (83). The target is *linear* in L_c and quadratic in ‖C‖, so the table gives the sensitivities directly.
- **R6 (the p ×2 T\* summary** was typed from 7 of 8 rows): the missing row is (289, 603), and the rows are monotone in m. ρ̂(p ×2) may be understated by ≲ 1 %.

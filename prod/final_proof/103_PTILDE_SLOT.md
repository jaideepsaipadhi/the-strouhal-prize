# 103 — P̃'s own slot: structural zeros, the P̃ row, and F-2 (round v23)

2026-09-28. Answers 102 §2a/R1 (the t←P̃·e←t loop, 53), REFEREE v22 on 98 (F-2 OPEN MAJOR, 119θ_T/θ_P) and MF4 (G_P = 0.665 at α = 1). Inputs: 59, 66 §3, 72 §1, 78 §§4.1, 5, 98, 102, `scripts/r101_nk.py` (imported, NOT edited). Script: `scripts/pt_slot.py` → `scripts/pt_slot.log` (≈1 min). **No other file was edited.**

## 0. Result

1. **c←P̃ = t←P̃ = g←P̃ = 0 exactly (Theorem 103-1, PROVED).** The D rows are velocity-only, and 98's column exists only if the global D pressure is replaced by 1_AP̃. This removes 102's 53-loop and 98's three entries. **F-2 is structurally absent.**
2. **P̃ gets its own row and slot θ_P (Theorem 103-2, PROVED algebra).** A is taken block lower-triangular in the order D → P → {e, ℓ}. Then **the whole P̃ column of Z₀ is 0** exactly when the pressure inverse is exact, A_PP∇ = I on X_P. P̃ becomes a sink and leaves the spectrum.
3. **The price moves; it does not disappear.** The inverse is exact on a *representable* X_P only with the Neumann projection Q_N. With Q_D (66), P̃←P̃ = I − ∇⁻¹Q_D∇ has norm **exactly 1**, which is a FAIL. But continuity at r = 99 (F-1) then forces the collar pressure on [99, 100] to extend P̃'s trace. That multiplies the e←t and e←g entries by √(1+κ_ext(m)²). This factor is **1.42 for m ≥ 264 (spatial tail) but 99.0 at m = 1 (Ê)**.

| case (ε = 1e-6 / 1e-5 / 1e-4) | Perron | ε* |
|---|---|---|
| 102 §2a (P̃ in e) 681/40.2 | 8.69 at every ε | none |
| **103, Q_N honest** 681/40.2 → C_TA 967, E_x 3980 | **0.619** / 1.21 / 2.56 | **5.4e-6** |
| 103, Q_N honest 300/5.29 → 426 / 524 | 0.420 / 0.687 / 1.39 | 3.6e-5 |
| 103 if the Ê pressure trace is free (Q_D-equivalent; 102 §2b) 681/40.2 | 0.368 / 0.508 / 0.979 | 1.07e-4 |

**Z₀ < 1 now holds at ε = 1e-6 on the rigorous-ish pair (681/40.2).** Previously no ε worked. The binding item is no longer G_P. It is **the m = 1 pressure trace of Ê** (E_x^eff = 99E_x against a threshold of 2103 at ε = 1e-5, or 54.9 at 1e-4). Target F* = 1.7e-18 (681/40.2) and 1.8e-16 (300/5.29): still OPEN.

## 1. Theorem 103-1 (structural zeros; resolves F-2) [PROVED]

**Setting (72 §1, 78 §4.1).**
- Every D row (core J, spatial tail T, time tail Ê) is b(x, y) = ⟨Lx, Ay⟩ with Ay ∈ H, and x is a **velocity** in 𝒱 (or in Ê).
- The D pressure is the global Leray pressure π(x) ∈ H¹(D). It is eliminated by P and is **not an unknown**. By de Rham on the bounded Lipschitz D, P N(u) = 0 ⇔ ∃p ∈ H¹(D) with N(u) + ∇p = 0, so the velocity-form D equation loses no solution.
- P̃ is an unknown of the A-block P-row (66 §3.2: G_P = ∇P̃ + B(u) on A). It is read by the T-row, through Lemma 3′'s p̃.
- A_D = (L_D)⁻¹-type block inverse (78 §4.1). Its columns are D data only, and A has no (D, P) or (D, T) block.

**Claim.** For i ∈ {c, t, g}, (I − A·DF)_{i,P̃} = −Σ_r A_{i,r}DF_{r,P̃} = 0.

*Proof.*
- DF_{r,P̃} ≠ 0 only for r ∈ {P-row, T-row}, because D rows do not contain P̃.
- A_{i,P-row} = A_{i,T-row} = 0 for i ∈ D.
- Hence the sum is empty. ∎

**Where 98's datum came from.** 98 §1 writes the Ê row as P L v = P f with f containing 1_A∇P̃, i.e. it books the *global* D pressure as the zero extension of P̃. With that booking the jump terms at 98 and 99 are real (the referee is right). But nothing in 72's pairing requires it: ⟨∇π, Ay⟩ = 0 for the true π ∈ H¹(D), and P̃ never enters.

**F-2** (the T rows at |k| < K_E carrying P̃ via Petrov–Galerkin tests Ay ∈ A(T)) is the same statement for the T rows. It is **absent**, so the referee's "fails if Y_T carries a spatial weight" check is moot.

**What must hold in the code.** The D residual of x̄ must be evaluated in velocity form, P N(ū) with the pressure solved globally, not with P̃ patched in on A. This is a REQUIREMENT on the residual script. I did not check it.

## 2. Theorem 103-2 (the P̃ row, own slot θ_P) [PROVED algebra; one design condition]

**Row.** F_P(u, P̃) = ∇P̃ + B(u) on A = [98, 99], where B is 66 l.50's Lamb/Bernoulli velocity part. DF_{P,P̃} = ∇ and DF_{P,u} = B.
- Slot norm: X_P = θ_P‖∇P̃‖_{L²(A)} (energy). This is recommended over 98's sup W|∇P̃|, because it makes ‖A_PP‖ = 1 exactly. The weight direction of 98 is unchanged (P̃ still carries ω_k ≥ w_k).
- Gauge: the circle mean of P̃ at r = 99 is 0, per harmonic k.

**Inverse.** A_PP := ∇⁻¹Q_N, where Q_N is the L²(A) orthogonal projection onto {∇q : q ∈ H¹(A)}. This is exact on X_P = H¹(A)/gauge, so **A_PP∇ = I**, the inverse constant is 1, and the P̃ diagonal is 0.

**Couplings (lower-triangular A):**
- A_{P,D} := −A_PP B A_D;
- A_{E,P} := −A_{E,T}DF_{T,P̃}A_PP for E ∈ {e, ℓ}.

**Z₀ column P̃** (edges out of P̃):
- c/t/g ← P̃ = 0 (Thm 103-1);
- e ← P̃ = −A_{eT}DF_{TP̃}(I − A_PP∇) = 0, and ℓ ← P̃ = 0 by the same formula;
- P̃ ← P̃ = I − A_PP∇ − A_{P,D}·0 = 0.

**The whole column is 0**, so P̃ lies on no cycle and Perron(6×6) = Perron(5×5 without P̃).

**Z₀ row P̃** (edges into P̃; they affect ‖A‖ and the target, not Z₀):
- P̃←t = P̃←g = θ_P A_PP B(I − A_DL_D)_{·,t/g} = 0, because those columns of I − A_DL_D vanish (78 §4.1);
- P̃←c = θ_P‖B‖_{→L²(A)}·‖(I − A_DL_D)_{·,c}‖ = O(ε);
- P̃←ℓ = θ_P A_PP B A_D L_{Dℓ}, which is O(t/g/c←ℓ);
- P̃←e = 0 (B reads nothing outside A, and supp ℓ ∩ A = ∅ by 66 l.170).

**Why not Q_D.** With 66's Q_D, A_PP∇ = ∇⁻¹Q_D∇ ≠ I on a representable X_P: the true pressure's trace at r = 99 is not constant in θ (98 §2). P̃←P̃ is then the map to the harmonic part h (Neumann at 98, h(99) = P̃(99)), and **its norm is exactly 1** (take P̃ = h). So Z₀ ≥ 1. Restricting X_P to q(99) = 0 loses the solution. **Q_N is forced.**

**The price (F-1 made quantitative).** Lemma 3′ needs p̃ ∈ H¹(98, 100) with p̃(100) = 0. So on [99, 100] the collar pressure must be the minimal-energy (harmonic) extension E of P̃(99, ·).

*κ_ext(m)* := sup‖∇Eq‖_{L²(99,100)}/‖∇q‖_{L²(A)}. The closed form is κ² = −φ′(99)/q′(99), with q and φ the mode-m harmonics fixed by q′(98) = 0, q(99) = 1, and by φ(99) = 1, φ(100) = 0. [PROVED formula; values float at 40 digits]

| m | 1 | 2 | 10 | 100 | 264 | ∞ |
|---|---|---|---|---|---|---|
| κ_ext | 99.0 | 49.5 | 9.93 | 1.31 | 1.010 | 1 |

κ_ext is monotone decreasing (checked on m ≤ 4000). m = 0 costs nothing, because of the gauge.

The collar residual becomes R = (I − Q_N)Lu on A plus Lu + ∇E(q(99)) on [99, 100]. By Cauchy–Schwarz, **‖R‖ ≤ √(1+κ²)‖Lu‖_{[98,100]}**, so:
- **e←t: C_TA × 1.421**, since the spatial tail has m ≥ 264 (72 l.135; M_far = 603 or 3000 is even better, at 1.4142);
- **e←g: E_x × 99.0**, since Ê contains m = 1.

The loss is physical: p = c·r cos θ has |∇p| = c but trace 99c. Re-slotting the trace as its own dof π₉₉ does not help, because the loop product g→(P̃/π)→e→c→g is similarity-invariant.

## 3. Perron with 102's inputs (`pt_slot.log`; 102 placeholders z_ce = 0.05, L_ℓg = 0.01, κ_Q^B = 4; S_gt variant)

| C_TA/E_x (base) | slot rule | Perron ε = 1e-6 / 1e-5 / 1e-4 / 3e-4 | ε* |
|---|---|---|---|
| 681 / 40.2 | Q_N honest (×1.42, ×99) | 0.619 / 1.21 / 2.56 / 3.71 | 5.39e-6 |
| 681 / 5.29 | Q_N honest | 0.429 / 0.723 / 1.47 / 2.13 | 2.97e-5 |
| 300 / 40.2 | Q_N honest | 0.615 / 1.20 / 2.54 / 3.67 | 5.56e-6 |
| 300 / 5.29 | Q_N honest | 0.420 / 0.687 / 1.39 / 2.00 | 3.58e-5 |
| 681 / 40.2 | Ê trace free (= 102 §2b) | 0.368 / 0.508 / 0.979 / 1.41 | 1.07e-4 |
| 681 / 40.2 | worst (×99 on both) | 0.962 / 2.02 / … | 1.13e-6 |

- E_x^eff thresholds (C_TA 681): **2103 at ε = 1e-5**, 54.9 at ε = 1e-4. So the base E_x must be < 21.2 (ε = 1e-5): 40.2 fails by ×1.9, and 5.29 passes.
- Target at ε = 1e-6: F* = **1.7e-18** (681/40.2, Z₀ 0.78, Z₂ 4.0e10) and 1.8e-16 (300/5.29), against 1e-12. **OPEN**, with the binder unchanged from 102 §3.3 (a_SS·Lip core θ_e⁻²).

## 4. Status table

| item | status | evidence |
|---|---|---|
| c/t/g ← P̃ (98's three entries, 102's 53-loop) | **CLOSED = 0** (structural) | Thm 103-1 |
| F-2 (T-row jump term 119θ_T/θ_P) | **CLOSED: absent** | Thm 103-1; REQUIREMENT: D residual evaluated in velocity form |
| P̃ row, slot θ_P, inverse constant | **CLOSED** (algebra): A_PP = ∇⁻¹Q_N, ‖A_PP‖ = 1 in the energy norm; column ≡ 0; row P̃←t = P̃←g = 0, P̃←c = O(ε) | Thm 103-2 |
| Q_D as P̃ inverse | **REJECTED**: P̃←P̃ norm 1 on a representable X_P | §2 |
| MF4 (G_P = 0.665) | **MOOT for Z₀**: G_P no longer enters any Z₀ entry | §2 |
| collar pressure extension price κ_ext(m) | CLOSED (closed form, float) | `pt_slot.log` [1] |
| Z₀ < 1 | **REDUCED**: passes at ε ≤ 5.4e-6 (681/40.2) up to 3.6e-5 (300/5.29), IND plug-ins | §3 |
| Ê pressure trace at low m (E_x ×99) | **OPEN, new binder** for ε ≥ 1e-5. Minimal missing input: a direct m-resolved bound of ‖∇E(q_v(99))‖ per ‖v‖_g (q_v = the Q_N pressure of L_kv) that beats κ_ext·‖L_kv‖ at m ≲ 10, or E_x < 21 | §2–3 |
| target F ≥ 1e-12 | OPEN (F* ≤ 1.8e-16) | §3 |

## 5. Self-referee

- **R1. Is the P̃-free D row legitimate for the Newton map, not just at the solution?** Yes. F_D(u) := P N(u) is a C¹ map in u alone. Its derivative has no P̃ column for every P̃ ∈ X_P, so this is a column statement with no restriction on X_P (unlike 98's Q_DD objection). The risk is purely bookkeeping: if 78/84's A_D or the x̄ residual was built with 1_AP̃ in the D rows, it must be rebuilt. 72 §1 says it was not.
- **R2. Does lower-triangular A cost anything?** The new blocks A_{P,D}, A_{e,P}, A_{ℓ,P} enter ‖A‖ and Z₂. They are *not* included in the F* numbers above: pt_slot reuses r101's ‖A‖, which has no P̃ row. They are bounded by ‖B‖·‖A_D‖ and ‖A_{eT}‖‖DF_{TP̃}‖. Expect ‖A‖ to grow by at most O(‖B‖_{→L²(A)}) ≈ O(C_U + Ω K) in the Ê rows. **NOT computed.** The target remains OPEN regardless.
- **R3. Is κ_ext sharp?** It is the exact sup for the ‖∇q‖ norm with the optimal extension, so the ×99 at m = 1 is sharp *for the chain* ‖R‖ ≤ √(1+κ²)‖Lu‖. It is not proven sharp for E_x itself, because Q_NL_kv at m = 1 may be much smaller than ‖L_kv‖. That is the open lever.
- **R4. The spatial-tail factor 1.42** assumes the t tail has |m| ≥ 264, as in 72. If any low-m spatial-tail modes exist, C_TA takes the ×99 as well; that is the "worst" row, with ε* = 1.1e-6.
- **R5. Everything in §3 is FLOAT and IND.** It inherits 102's placeholders, 87's E_x, and 101's C_TA. The E_x = 5.29 rows are conditional on 87-N.
- **R6. F-1 is only partly answered.** The extension E defines F's collar pressure on [99, 100] as E(P̃(99)). The T-row owner must confirm that F's transmission row uses exactly this p̃, so that DF_{T,P̃} is as assumed. Lemma 3′ holds for any such p̃ (66 §3.1, step 1 uses no PDE).

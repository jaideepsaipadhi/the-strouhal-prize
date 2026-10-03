# 301 — Level-2 repair after 299 (item 4), and its effect on item 6

Scripts are in `scripts/a301/`:

| script | purpose | log |
|---|---|---|
| `verify299.py`, `verify299_gauss.py`, `verify299b.py` | independent arb check of 299 | `*.log` |
| `route301.py` | w_G obstruction, the tail-energy identity, the junction formula, the crude-constant test | `route301.log` |
| `chain301.py` + `sens301.sh` | chain297 with an X-readout inflation lever XF (planning) | `sens301.log` |

No other file is edited.

## 0. Verdict
| item | status |
|---|---|
| 299 claim | **CONFIRMED** independently (arb, two test families, both different from 299's) |
| primary route (a): level 2 in w_G | **FAILS, structurally.** It does not just lose constants; see §2 |
| fallback (b): tail energy for ‖s v′‖ | **REDUCED.** The identity is exact, and the P-level decays at rate 2λ₀. The Q̂ level does **not** close with crude constants: its interior leak is 2.69 against 1.94. It needs a sharp quadratic-form (numerical-range) bound (§3) |
| fallback (c): level-3 energy | not attempted |
| **item 4** | **OPEN (reduced).** There is still no valid replacement for 265 R1, so n₀, n₁, LkJ, m₂ and the loop/budget numbers of 297 remain unproved |
| **item 6** | **CLOSED structurally; numbers CONDITIONAL.** The Lemma 300 inequality is unaffected. C_ag uses n₀, n₁, which are still unrepaired chain outputs. Its margin is n₁/n₀ ≤ 3.2e4 |

**Loop / threshold.** No rigorous new value exists. The planning value is unchanged: loop 0.3230 and threshold 0.6430 at XF = 1. Sensitivity (§4): the loop stays < 1 for an X-readout inflation **XF ≤ 2.9** (XF 2: loop 0.6465, threshold 0.669).

## 1. Independent verification of 299 (arb, prec 128)
`verify299b.py` does not use 299's construction. Its k is itself a polynomial bump (1−t²)⁶, with no e^{−m} transform. The flux is fixed by a second bump. Q′ is computed in k-variables:
- true derivative: Q′ = −⟨L²k, k⟩_w − X²;
- chain derivative: −2X².

The table below gives C/X² (the commutator relative to X²; the chain needs 0) and the true Q′/X² (the chain asserts −2). The k-bump centres are listed first, then the bump length l.

| weight | k-bumps, l | C/X² | true Q′/X² |
|---|---|---|---|
| r8c | 6.5, 13; 1.5 (straddles R) | 1.5407 | −0.459 |
| r8c | 15, 30; 5 | 1.9487 | −0.0513 |
| r8c | 50, 100; 25 | 1.9336 | −0.0664 |
| r8c | 150, 300; 15 | 1.99699 | −0.0030 |
| w_G | 3, 5; 1 | 0 ± 2e-25 | −2.0000 |
| w_G | 10, 20; 3 | 0 ± 6e-22 | −2.0000 |

- `verify299.py` reproduces 299's own table digit for digit.
- In w_G the commutator vanishes to arb precision.
- **299 is correct.** In the r8c weight, 265 R1's dQ ≤ −2(1−a)X² + 2XS is false, since C/X² → 2.

## 2. Route (a), w_G = e^{η²/4} for level 2: why it cannot be used
In w_G, L = ∂² + (η/2)∂ + 1 is exactly self-adjoint, and Q′ = −2X² holds (verified above). The route still fails for two independent reasons. Each is structural, so no recertification of constants can rescue it.

1. **The ν∂ₓ² commutator is unbounded in w_G.** The elliptic correction gives, per unit τ, the weight commutator q[m′²η² + m″η²/2 + 3m′η/2] with q = ν/(2R₀). This is r8c's C1z/C2z. With m′ = η/4 everywhere it equals q(η⁴/16 + η²/2), which grows without bound (arb, `route301.py` (A)):

   | R₀ | q | uses up the whole gap at η* | reaches 0.03 at η |
   |---|---|---|---|
   | 200 | 7.69e-5 | 21.26 | 8.89 |
   | 300 | 5.13e-5 | **23.55** | 9.84 |
   | 400 | 3.85e-5 | 25.32 | 10.57 |

   So Q_G′ has no sign for functions supported beyond η ≈ 23.5. This is exactly why r8c caps the weight. Its tail has bounded ηm′ → 2c, which is the A_ROUND4 l.1180 remark "zone-2 commutator 97 % of U … is gone".
2. **No comparison constant exists.**
   - w_G/w_{r8c} = e^{2(η²/8 − m)} grows like e^{η²/4}/|η|^γ on the tail. So nothing certified in w_{r8c} controls ‖·‖_{w_G}.
   - Membership of k₁ in H¹(w_G) is also unprovable. The only pointwise tail control is the Round-16 barrier e^{−β(r−x)} (β < 1/(2ν)). That barrier is Gaussian in η only while |y| ≪ x; for |y| ≳ x it decays only like e^{−c|y|}, and k₁²w_G ~ e^{−2c|y| + y²/(4νx)} is not integrable.
   - A hybrid weight (Gaussian up to η₂, then capped) has the skew 2s again beyond η₂. It is the same problem moved outward. Its benefit would come only from a tail-smallness lemma, discussed next.

**What remains true.** A_ROUND4 referee 14(c) raised this exact skew for the Round-7 weight in 2026-08. Rounds 15/16 then dismissed it with the tail barrier, because the skew began at η_c = 31.6, where k₁ ≤ e^{−150}. **r8c later moved the junction to R = 7.** There the barrier gives only e^{0.2·30}·C_mv·e^{−0.2·49} ≈ 0.2 relative to the norm, which is not small. So the Round-16 argument does not carry over to r8c. This is the root cause of 299.

## 3. Fallback (b): the tail energy. Exact identities and where it stands
Notation on the tail η > R = 7 (and symmetrically for η < −R):
- v = e^m k;
- v_τ = −H v + D v + Σ, with H = −∂² + λ₀ and D = 2s∂ + s′;
- s = √(η²/16 − c), c = λ₀ + ¾ = 1.73;
- σ = s − s_R ≥ 0, with s_R = 1.1543, s′_R = 0.37900 and s″ = −4c/(η² − 16c)^{3/2} < 0.

**Lemma P (PROVED; identity checked symbolically in sympy, and on a concrete v by quadrature: residual 1.6e-33).** Let P := ∫_R^∞ σ²v′². The weight ρ = σ² satisfies ρ(R) = ρ′(R) = 0, so no junction terms appear, and

  ½P′ = −∫σ²v″² + ∫[−λ₀σ² − 2s_R s′σ + s′² + σs″] v′² + ∫σ²s″ v v′ + ⟨σ²v′, Σ′⟩.

The bracket is ≤ −λ₀σ² + s′_R². Hence

  P′ ≤ −2λ₀P + 2s′_R²‖v′‖²_tail + 0.188‖v‖‖v′‖ + forcing,

where:
- the coefficient 0.188 comes from 2 sup σ²|s″| ≤ 2c/(16 s_R) (s″ = −c/(16s³)), and 2s′_R² = 0.2873;
- **P decays at rate 2λ₀ = 1.96**, and it is driven only by Q-type quantities;
- after one integration by parts, the forcing needs ‖σΣ‖_tail. **New data requirement (OPEN):** an η-weighted tail row for the k₁ sources.
  - The Gaussian-localised sources (εLT̃k, εZk, G-carrying M terms) have e^mG ≤ e^{−η²/8} ≤ 2.2e-3 at R, so their row is a sup-coefficient bound, not an L² data bound.
  - The κ-fold and ν∂ₓ² pieces are coefficient terms (relative size e₀F₀ ≈ 0.028 and q).

**X-readout from (Y, P, Q).** With Y = ‖H_pw v‖:

  X ≤ Y + ‖Dv‖, and ‖Dv‖ ≤ 2√P + 2s_R‖v′‖ + s′_R‖v‖.

So once a level-2 inequality in (Q̂, Y) holds, every X-readout (LkJ, m₂, the ∂_τ readout) is bounded at the cost of a factor XF with explicit pieces.

**The Q̂ level (OPEN).** Write Q̂ = Q − s_R Σ_± v(±R)². This correction removes the jump term, which was checked in 299. The level-2 inequality becomes

  Q̂′ = −2Y² + 2⟨Dv, Hv⟩_pw + 2⟨Σ, Hv⟩.

The exact tail formula (sympy + quadrature agree to 12 digits, `route301.py` (C)) is

  ⟨Dv, Hv⟩_tail = s_R v′(R⁺)² − λ₀s_R v(R)² + s′_R v v′(R⁺) − ½s″_R v(R)² + ∫(2s′v′² − ½s‴v²).

- **Interior term.** 4∫s′v′² ≤ 4s′_R(1 + 3/(4g))·Q = **2.69 Q**, against the dissipation 2Y² ≥ 2gQ = **1.94 Q**. Measured relative to Y², the leak is 2.77Y² against 2Y². **Crude constants FAIL either way.**
- **Junction term.** +2s_R v′(R⁺)² has the wrong sign, and the trace inequality costs O(√Q·Y).
- **Arb witnesses.** The true decay is fine: Q′/Q ≤ −1.97 in every r8c witness. So the loss comes from the crude estimates, not from the dynamics.
- **What would close it.** A sharp bound
  - sup over admissible v (odd, flux-free, with r8c's gap class) of [2⟨Dv, Hv⟩_pw − θY²]/Q̂ ≤ c_θ with (2 − θ)g − c_θ > 0.

  This is a generalised eigenvalue problem for the explicit operator pair. It can be certified the same way as r8c's C1 gap: exact 1F1 pieces on the core, constant potential on the tail. It is **not done here**.

## 4. Planning sensitivity (`sens301.sh`, float on arb inputs, the 297 AT levers, R₀ = 300, D = 1.47)
XF multiplies LkJ, and through it m₂ and every X-readout. n₀, n₁ and Gw are left unchanged.

| XF | LkJ | m₂ | b0_A | **loop** | Z2_00 + Z2_def | Z2 | **threshold (b 294)** |
|---|---|---|---|---|---|---|---|
| 1 (297) | 4.478 | 12.24 | 19.515 | **0.3230** | 15.10 | 1656.93 | **0.6430** |
| 1.5 | 6.717 | 17.71 | 23.38 | 0.4768 | — | — | — |
| 2 | 8.956 | 23.18 | 27.25 | **0.6465** | 43.66 | 1724.5 | **0.669** |
| 2.9 | 12.99 | 33.03 | — | **0.9919** | 85.56 | 1823.6 | 0.708 |
| 3 | 13.43 | 34.12 | 34.99 | 1.0335 (FAIL) | — | — | — |

- The Z2 column uses Z2 = 1372.6 + 248.6 + ((1.538)² − 1)(Z2_00 + Z2_def), and the threshold is 3.3e-7·4·Z2·294 (assemble297 form).
- ln B < 64.0754 is independent of the level-2 chain, so it is unchanged.
- **Consequence.** A repaired chain closes the loop if its X-readout inflation stays below 2.9, and it moves the threshold by at most about +0.07.
- The P-route's ‖Dv‖ pieces (2s_R‖v′‖ ≈ 2.3√Q, and 2√P with P ≲ Q-scale/λ₀) make XF ≈ 1.5 to 2.5 the plausible range. That fits inside the slack, but it is **not proved**.

## 5. Item 6 (Lemma 300) with this status
- The inequality |φ(η_b)| ≤ e^{−η_b²/8}(‖φ‖_w‖φ′‖_w)^{½} uses only that w is nondecreasing and that φ is odd. It is unaffected.
- n₀ = sup‖φ‖_w and n₁ = sup‖φ′‖_w are Q-type quantities. They do not come from an X-readout. But their 297 values came from Gw, whose derivation used the false X-dissipation. So the numbers are **CONDITIONAL** on the Q̂ level of §3.
- The use made of them is robust. Lemma 300 needs only C_ag ≤ C_mv, which holds for any n₁/n₀ ≤ 3.2e4. So any finite repaired (n₀, n₁) of the expected size keeps Δln B ≤ 0.
- **Item 6: CLOSED structurally; the C_ag numbers stay CONDITIONAL on the item-4 repair** (as Referee 300 Note 1 said).

## 6. What remains (item 4)
1. A sharp Q̂-level bound: certify (2 − θ)g − c_θ > 0 for the pair (H_pw, D_pw), including the junction terms.
2. The η-weighted tail data row ‖σΣ‖ for the k₁ sources (sup-coefficient form).
3. Assemble: (Q̂, P) Grönwall, then n₀, n₁, Gw, then LkJ and m₂ through XF. Rerun with `chain301.py` (lever XF, and GHAT for the Q̂ gap), then assemble297.

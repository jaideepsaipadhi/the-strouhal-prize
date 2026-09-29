# 73 — Wall block under the energy time tail: which entries survive

2026-09-28. Inputs: 44, 50, 39 (§7), 24 (§2.2, the near-wall 6.34e3), 47 §1/§6, 59, 63 §1–§2, 52 §1, REFEREE_LOG "referee of 44, 50, 52, 54, 62" and "referee of 58, 59, 61", 02 v14–v16.
**02_LEAF_LEDGER.md was NOT edited. No other proof file was edited. No scripts were run: the step-0 determination makes items (1)–(5) moot, so there was nothing to compute.**

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 0 | Do the wall-block entries (39/44/50 Bessel-layer b row and d½ slots, 24's near-wall b) survive under 59 (GP-E, K_E ≈ 130–340 at q ≤ ½; 290–340 at the realistic G ≈ 11–15)? | **No. None survive, for k < K_E or for k ≥ K_E.** §1 | PROVED (a reading of 47/59/63), conditional on option A being the architecture |
| 1 | Lemma MP for complex U | Moot under A. The repaired proof is written out in §3 for the E(i) fallback (2 lines, per referee B1) | PROVED (fallback only) |
| 2 | ε₀ (Lemma M remainder) | Moot under A. Not done | OPEN (E(i) only) |
| 3 | Rigorous sup over r_e | Moot under A. Not done | OPEN (E(i) only) |
| 4 | 24's near-wall 6.34e3 | Moot under A. It is the A5 interior-parametrix b row, which is E(i)-only (63 A5) | OPEN (E(i) only) |
| 5 | Large k for the arb d½ slots | Moot under A. No wall d½ slot exists at any k. The finite-range "run all k < K_E" is also unnecessary | OPEN (E(i) only) |
| N | **New target** | The wall b row drops out of σ*. B = B_core (the J b slot, 63 A1, OPEN). The best statement is 63's E-ii line: **target ≤ 1.1e-10**, bound by A8 (3.88e3), before B_core is known | arithmetic as 63; INDICATIVE |

## 1. Determination

1. **Where the layer lives.** The Bessel wall layer (30 §6.1, 39 Lemma K, 44) is part of the **sup parametrix** on D. It appears in ‖A‖ only as block **A6**, "tail wall layer 𝓛(I − 𝒯)⁻¹𝔰 → d½, b". 63 §2 marks A6 **E-i only**. 63 §3 adds: "Under E-ii there is no Bessel layer loop in D". The same holds for A13 (𝔄_w, 𝔅_w).
2. **k ≥ K_E.** 59 §1 deletes 19's sup-GP rows on D for |k| ≥ K_E. 59 §4 table: "E → vorticity sup slots e₀, d½, b: none exist for |k| ≥ K_E on D". So there is no wall b row and no wall d½ at large k. 44 §1 (E(ii)) and 47 §6 say the same. **The s-uniformity problem (44 §4, 50 §1.6, 39 §7(c)) does not arise.**
3. **k < K_E.** Here D is J ⊕ T with K_c = K_E (63 §1.1). The composed blocks are A_{S,j} = C_{S,j} with C = J(QLJ)⁻¹Q, the certinv core inverse, and A_T = θ_T L_tt⁻¹(P_T − L_tcC) (63 §1.2, RC-28 C8).
   - Neither contains the sup parametrix, the Bessel layer, or 20/24's interior wall kernels.
   - The d½ and b slots still exist, but only as **S-slots evaluated on J-functions** (63 A1). Their values come from certinv outputs through the basis constants Φ_k. That is a finite-dimensional norm computation. It is not a layer bound, and none of 44's lemmas apply to it.
   - T feeds no vorticity sup slot (47 §1, "what level 2 does not give").
4. **24's 6.34e3.** This is the near-wall E_α factor on the **interior-parametrix** b row (24 §2.2 l.162). Under E it sits in block A5, which 63 marks E-i only. It leaves A with the rest of the parametrix.
5. **Answer: no wall-block entry survives for k < K_E.** 44 §1 already says the wall b row is needed only if the sup-GP rows (E(i)) are used, and 59 removes them.

**Conditions under which this reverses.**
- (a) GP-E fails. It is A-W-N (59), but the D1-b pressure term (59 R4, K_E + ~200), the annulus m = 0 identity (C59-1) and 65 R1 (tail coercivity in the w-frame) are open. If GP-E fails, the fallback is E(i)/option B, and every OPEN item in §0 rows 1–5 comes back, **uniformly in k ≥ K_GP (~700–800 per 60)**.
- (b) Someone bounds A1's core b slot through a parametrix instead of through certinv. That reintroduces the layer at k < K_E, and a finite enumeration over k < K_E (50's per-k arb mode) would then suffice.

**Inconsistency flagged (not resolved here).** 52 §1 charges a *parametrix* collar e-slot for 26 ≤ |k| < K_E. Under 63 §1.2, the S-slot outputs at |k| < K_c are certinv outputs C_{S,j}, not parametrix outputs. The two readings disagree for k < K_E. If 63's reading is correct, 52's e-block number belongs to A1's Φ-constants and not to a parametrix functional. The owner should decide this before the D1 blocks are finalised. It does not affect the b-row/d½ conclusion, because 63 A6/A5 are E-i-only under either reading of the collar.

## 2. Target

With A5/A6 gone, 63 §5.2's E-ii line applies: E = 3.88e3 (A8), B = B_core (OPEN), and **target ≤ 1.1e-10**. It is an upper limit because B_core ≥ 0.

The b-row risk moves to **63 R3**: the core b slot carries an inverse-inequality growth of ~Λ_P²/ν·κ_R (crude ~5e6). The new top b-row item is therefore that constant, computed from certinv plus Φ_k, together with the blockwise Y₀ of 63 §1.4. It is not a wall-layer bound.

## 3. Fallback record: Lemma MP for complex U (replaces 44 §2.3's proof; E(i) only) [PROVED]

U = Σ_{n≠0}c_n r^{−|n|}e^{inθ} = h₁(z) + conj(h₂(z)), where:
- h₁ = Σ_{n<0}c_n z^{n};
- h₂ = Σ_{n>0}c̄_n z^{−n}.

Both are holomorphic in |z| > 1 and O(z⁻¹). Then ∂_zU = h₁′ and ∂_z̄U = conj(h₂′), so |∇U|² = 2(|h₁′|² + |h₂′|²).

φ := |zh₁′|² + |zh₂′|² is a sum of squared moduli of holomorphic functions. It is therefore subharmonic, and φ → 0 at ∞ (h′ = O(z⁻²)). The maximum principle on 1 + ε ≤ |z| ≤ R, with R → ∞, gives r²|∇U|² ≤ max_{|z|=1+ε}|∇U|². Letting ε → 0 is justified as in 44. With W ≤ √6·r this gives sup W|∇U| ≤ √6·max_{|z|=1}|∇U|. The statement of 44 is unchanged. The referee checked it numerically (ratio 1.000). ∎

## 4. Self-referee

| # | objection | verdict |
|---|---|---|
| S1 | "The core b slot on J is still a b row near the wall — isn't that the wall block?" | No. It is sup ϖ²W\|∇ω\| of a finite-dimensional certinv output, bounded by the basis constants Φ_k (63 A1). No layer kernel appears. It is OPEN, but as A1/R3 and not as 39/44/50. **Survives.** |
| S2 | "K_E may rise by ~200 (59 R4). Does that bring the layer back?" | No. A larger K_E widens J ⊕ T, not the parametrix. The layer returns only if GP-E fails (condition (a)). **Survives.** |
| S3 | "Is the 6.34e3 an E-ii item via the interface/collar?" | 24's 6.34e3 is the D-interior near-wall term (x within ½ of r = 1), not the [98, 100] collar. 63 A5 is E-i-only. **Survives.** |
| S4 | "59 is only A-W-N; 65 R1 blocks tail coercivity." | Correct. The whole file is conditional on option A. The fallback carries every item in §0 rows 1–5 unchanged, with k ≥ K_GP → ∞. **Stated.** |
| S5 | "52 vs 63 conflict." | Real, and flagged in §1. It does not change this file's conclusion. |

## 5. Proposed ledger lines (for 02; not edited here)
- **Wall block (39/44/50) under 59 option A: NOT NEEDED at any k.** A5 (including 24's near-wall 6.34e3), A6 and A13 are E-i-only (63). 44's B1–B5 and 50's A2 (large k) are moot and carried only as E(i)-fallback items. 44 Lemma MP proof replaced (73 §3).
- The b-row input to σ* becomes B_core (63 A1/R3, OPEN). Target ≤ 1.1e-10 (63 E-ii), INDICATIVE.
- New flag: 52 (parametrix collar at 26 ≤ k < K_E) vs 63 §1.2 (S-slots = certinv outputs). Decide which is correct.

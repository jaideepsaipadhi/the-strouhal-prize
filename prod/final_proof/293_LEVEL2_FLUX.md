# 293 — Level-2 energy and the flux mode: where the gap meets k, the repair, and the loop at R₀ 300

Scripts: `scripts/a293/` (OMP_NUM_THREADS=1, each < 1 min).

| script | what | run |
|---|---|---|
| `fluxl2.py` | arb: β, C0, F1, 1/g*, g* (reuses a288/fluxgap.py objects) | `PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 fluxl2.py` |
| `loop293.sh` | loop288 plus the level-2 repairs below; `RATEG` set = variant B | `PHIK=1.266553 D2FAC=1.327080 C0=1.421285 F1=1.427531 IGS=1.328238 [RATEG=0.752878] R0V=300 bash loop293.sh` |
| `loop_check288.txt` | C0=F1=1, IGS=1/g: reproduces 288 exactly (0.3030, b0_A 15.998) | — |

## 1. Diagnosis. Answer: **YES, the gap is applied to k**
The level-2 unknown is k (265 §1 table: Q = −⟨L k, k⟩_w, test function −Lk; X = ‖Lk‖_w). agrp_unified l.4 / 265 l.29 use two gap facts **on k**:
- (G1) X ≥ √(gQ), via Q ≤ X‖k‖ ≤ X²/g (266 R2). This gives the decay Q′ ≤ −gρQ + S²/ρ.
- (G2) Q ≥ g‖k‖² (and the k′ readout from Q). These are the readouts n₀ = Gw/(√g q_e) and the Gw/q_C part of n₁.
- Also (G3): the 1/g in c_τ = ((1+a) + ε₀T/(2g q_e))/q_e of m₂ is ‖k‖ ≤ X/g.

k = (I − εT₀)φ is not flux-free (282: ∫η T̃G⁽³⁾ ≠ 0), so none of (G1)–(G3) is justified as written. No step shows the estimate is applied to a flux-free quantity.

## 2. Lemma F₂ (level-2 flux split). Status: **PROVED, conditional on the w-symmetry of L already used by the chain**
Split k = k_⊥ + αG′ as in 288: α = f(k)/f(G′), LG′ = 0, Lk_⊥ = Lk.
- **Pointwise α bound in ‖k‖.** f(k) = −εf(T₀φ), |f(v)| ≤ 2√psn‖v‖_w, and ‖φ‖ ≤ ‖k‖/(1 − εT^w) (Neumann). So |α| ≤ β‖k‖, with β = ε₀T^w√psn/(√π(1 − ε₀T^w)).
- **Q sees only k_⊥.** Since Lk = Lk_⊥, Q(k) = −⟨Lk_⊥, k_⊥⟩_w − α⟨Lk_⊥, G′⟩_w = Q(k_⊥) − α⟨Lk_⊥, G′⟩_w. The cross term is −α⟨k_⊥, LG′⟩_w = 0 **if L is w-symmetric**. That is the hypothesis 265 R1 already requires for Q′ = 2⟨k_τ, −Lk⟩ ("inherited from r8c, cite it"). No new assumption is added, but it is not reproved here (see §4).
- **(G1) repaired.** X² = ‖Lk_⊥‖² ≥ gQ(k_⊥) = gQ(k). **The decay rate g is unchanged.**
- **(G2) repaired.** ‖k‖ ≤ ‖k_⊥‖ + β‖G′‖‖k‖, so ‖k‖ ≤ C0·√(Q/g), with C0 = 1/(1 − β‖G′‖). Similarly ‖k′‖ ≤ ‖k_⊥′‖ + β‖G″‖‖k‖ ≤ F1·(old readout), with F1 = 1 + β‖G″‖C0/√g.
- **(G3) repaired.** Replace 1/g → 1/g* = 1/g + â‖G′‖ (288 Lemma F, pointwise in X). ∎

**Values** (arb upper, R₀ 300, D 1.47, ε₀ worst case; Lemma M):

| β | β‖G′‖ | C0 | F1 | 1/g → 1/g* | g* |
|---|---|---|---|---|---|
| 0.314864 | 0.296411 | 1.421284 | 1.427530 | 1.029972 → 1.328237 | 0.752878 |

**Variant B (no w-symmetry granted for the cross term).** Here (G1) is derived as Q ≤ X‖k‖ ≤ X²/g*, so the rate is g → g*, including the Schur r₀. (G2) then still needs B(k_⊥, G′) = 0, so **B is a sensitivity check, not a proof**.

## 3. Loop at R₀ 300 (D 1.47, κ 1.2666, QT 0, d₂ × 1.32708). Status: **CLOSED (float on arb inputs), conditional on §2's symmetry**

| | a(τ₀) | Γ₁ | n₀ | n₁ | m₂ | b0_A | Z2_00 | loop |
|---|---|---|---|---|---|---|---|---|
| 288 (reproduced) | 0.68418 | 1.357 | 2.985 | 4.557 | 11.959 | 15.998 | 1.739 | 0.3030 |
| **293 A (Lemma F₂)** | 0.68418 | 1.357 | 4.243 | 6.493 | 12.216 | **19.373** | 2.106 | **0.3216** |
| 293 B (rate g*, sensitivity) | 0.68418 | 1.452 | 4.332 | 6.630 | 12.216 | 19.600 | 2.131 | 0.3313 |

**Final loop value: 0.3216 < 1.** Under the most pessimistic rate it is 0.331.

## 4. Status / caveats
- Level-2 flux flag: **REPAIRED** (Lemma F₂). The loop is 0.3216.
- **The proof rests on the w-symmetry of L** (cross term ⟨Lk_⊥, G′⟩_w = 0). The chain already uses it (265 R1), but it is cited, not proved. In the r8c weight (Gaussian core |η| ≤ R = 7, a non-Gaussian outer w) L = ∂² + (η/2)∂ + 1 is w-symmetric only where w′ = (η/2)w. **This needs checking.** If it fails outside the core, both Q′ = 2⟨k_τ, −Lk⟩ and Lemma F₂ pick up an outer-tail correction. It is expected to be tiny (G′ ~ e^{−η²/4}), but it is not computed. **OPEN.**
- Not audited, same class: the 1/g in a_g's Z/(g(1 − ε₀T)) term and in Δa's (F₀ + F₁)/g. 282 treats both as φ-quantities, via the κ-scaling of the rows.
- Owed, now larger: b0_A 19.37 (288: 16.00) must be propagated into Z2_00/Y. The loop's own Z2_00 is 2.106.
- Inherited: the rows are IND stand-ins; T₀ = T̃ and T^w as in 282/288.


## Referee (v63, 2026-10-01)
ACCEPTED_WITH_NOTES. Diagnosis (G1)–(G3) is correct.
- **w-symmetry check.** L = ∂² + (η/2)∂ + 1 satisfies w(Lu) = (wu′)′ + wu iff w′ = (η/2)w, i.e. w = e^{η²/4}. So L is formally w-symmetric exactly in the Gaussian weight. The boundary terms w(u′v − uv′) vanish for the decaying classes; for G′ ~ ηe^{−η²/4} the product wG′ ~ η.
- **The cross term is robust anyway.** In w = e^{η²/4}, ⟨v, G′⟩_w = −½∫ηv = −½f(v). Integration by parts gives f(Lu) = −∫u′ − ∫ηu + ∫ηu = 0 for odd decaying u, with no weight needed. So ⟨Lk_⊥, G′⟩_w = 0 holds on the Gaussian part of w unconditionally.
- **The only correction is the r8c outer tail |η| > 7:** ∫Lk_⊥·G′(w − e^{η²/4}). It is bounded by sup|G′(w − e^{η²/4})| on the tail, which is ≲ e^{−49/4} relative if w ≤ e^{η²/4} there. It is small but owed (one-line arb).
- **Q′ = 2⟨k_τ, −Lk⟩ (265 R1) does need full symmetry.** The same tail correction applies there.
- Loop 0.3216 is accepted (float on arb). Variant B (0.331) is a sensitivity check only.
- Owed: b0_A 19.37 into Z2/Y, and the a_g/Δa 1/g audit.

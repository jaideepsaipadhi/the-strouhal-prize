# 282 — The φ → k factor made rigorous (w-weight, arb); loop at R₀ 300; Lemma M on D ∈ (0, 1.47]

Scripts: `scripts/a282/` (OMP_NUM_THREADS=1, each < 1 min).

| script | what | run |
|---|---|---|
| `phik.py` | κ, c₀^φ, c_d^φ in arb, w-weight, from the r8c config (R = 7). PPL_D may be an interval. | `PPL_NU=0.03076923076923077 PPL_D=0.001,1.47 R0V=300 python3 phik.py` |
| `loop282.sh` | `re65/agrp_unified.py`, unchanged, with cd and F₀ʳ, F₁ʳ scaled by env PHIK. This answers Referee 272 R4's "φ-factor flag" request. | `PHIK=1.266553 R0V=300 bash loop282.sh` → `loop_R{200,250,300}.txt` |

## 1. Lemma K (the φ → k factor). Status: **PROVED** (arb inputs, w-weight)

**Setting** (272 §4). k = (I − εT₀)φ. Here φ = k₁ is the unrepaired unknown: odd and flux-free. X = ‖Lk‖_w with L the pure OU operator. The fold needs c₀^φ = sup‖φ‖_w/‖Lk‖_w and c_d^φ = sup‖φ′‖_w/‖Lk‖_w.

**Input.** The r8c inequality is CLOSED (arb). It is the first summand of a_g (agrp_r8c_Dint l.249):
 ‖εLT₀φ‖_w ≤ ε(C_L + εl)/(1 − εC_L) · ‖Lk‖_w, where l = lk/(1 − ε₀T) and εC_L < 1.

**Lemma K.** For 0 < ε ≤ ε₀,
 ‖Lφ‖_w ≤ κ(ε)‖Lk‖_w, with κ(ε) := 1 + ε(C_L + εl)/(1 − εC_L).
Consequently c₀^φ ≤ κ/g and c_d^φ ≤ κ·s1g, where s1g = (1/g + 1/g²)^{½} = c_d.

*Proof.*
- Lφ = Lk + εLT₀φ. The triangle inequality and the input give the bound on ‖Lφ‖_w.
- φ is odd and flux-free, so the r8c gap bounds apply to φ itself: ‖φ‖_w ≤ ‖Lφ‖_w/g and ‖φ′‖_w ≤ s1g‖Lφ‖_w.
- κ is increasing in ε, so ε = ε₀ is the worst case. ∎

Note: T₀ does **not** preserve the flux-free class. For example, ∫η·T̃G⁽³⁾ = 1.2533 ≠ 0 (mpmath). So k in general carries a G′ component. The lemma applies the gap bounds only to φ, where they are legitimate. Whether the chain's c_d bound for ‖k′‖/‖Lk‖ (272 §4) must handle this G′ component, or already does so through Z, is **flagged for the referee and not resolved here**.

**Values** (arb upper bounds; D ∈ [0.001, 1.47] as an arb union, which gives the same upper bound as the point D = 1.47):

| R₀ | ε₀ (D 1.47) | κ | c₀^φ ≤ κ/g (pure 1/g) | c_d^φ ≤ κ·s1g (pure) |
|---|---|---|---|---|
| 200 | 0.16716 | 1.360204 | 1.40746 (1.03474) | 1.97367 (1.45101) |
| 250 | 0.14951 | 1.304192 | 1.34576 (1.03188) | 1.88844 (1.44798) |
| 300 | 0.13649 | **1.266552** | 1.30451 (1.02997) | 1.83139 (1.44597) |

Inputs: C_L^w = 1.35149, T^w = 1.67512, lk = 1.36320, g = 0.97090 (R₀ 300).

**Comparison with 272.**
- The IND H-space Galerkin value (≤ 1.033, `cdphi.py`) stays the **sharp** estimate. It is still IND, because it is in the wrong weight and uses float Galerkin.
- The rigorous κ is 1.27 at R₀ 300. It is crude because C_L^w = 1.35 is an operator-norm bound, while 272's sup sits at the G‴ mode, where T̃ is small.
- Closing the gap needs a w-weighted interval Galerkin computation of sup‖LT₀L⁻¹‖ with a tail bound. That is **OPEN (optional)**, because the rigorous κ already suffices at R₀ 300.

## 2. Propagation into the group-A loop (D 1.47, QT 0). Status: **CLOSED (float on arb inputs)**, same class as 270/272

cd → κ·1.451011, and F₀ʳ, F₁ʳ → κ·(0.382, 0.425). This also scales them in the level-1 fold, which is conservative. The rows are still the IND stand-ins.

| R₀ | 200 | 250 | 300 |
|---|---|---|---|
| loop, rigorous κ | 3.014 | 0.601 | **0.302** |
| loop, 272 (IND 1.033) | 1.317 | 0.467 | 0.264 (reproduced: 0.2635) |
| loop, no factor | 1.246 | 0.455 | 0.259 |
| b0_A, rigorous κ | — | — | 15.95 (272: 14.40) |

- At R₀ 300 the loop is 0.302 < 1, so the working choice stands with a rigorous factor.
- R₀ 200 is further out. R₀ 250 still passes (0.60).
- Downstream rows fed by b0_A (Z2_00, Y) move by about +11% in b0_A at R₀ 300. They are **not** rerun here (owed).

## 3. Lemma M on the extended range. Status: **PROVED**

**Lemma M (extended).** Take D ∈ (0, 1.47]. D enters group A only through A = D/√(4πν) and ε₀ = A/√R₀ (agrp_r8c_Dint l.49), both linear in D. Every quantity in 253 §2.2 is non-decreasing in D on (0, 1.47]: Γ, Γ_g, a_g, d₂, Γ₁, Gw, n₀, n₁, LkJ, m₂, b0_A, the loop, r8a, the arb236/a199 §5 B, and κ. The B2 gap caps are non-increasing in D, and their worst case is also at 1.47. So every bound evaluated at D = 1.47 holds for all D ≤ 1.47.

*Proof.* The 253 §2.2 term-by-term argument uses exactly three things:
- (i) positivity of 1 − εT, 1 − εC_L, 1 − εC and δ(e) = g(1 − k(e)) − e c₂(e) for e ∈ (0, ε₀];
- (ii) monotone dependence on ε₀ of explicit expressions;
- (iii) the fact that T, C, C_L, Z, lk, g, k(·), c₂(·) are D-independent. They depend only on the weight, R and λ₀ (config), and k(e) = eC/(1 − eC), c₂(e) = Z/(1 − eT) are functions of e alone. This settles 253 Referee R2's request.

Each of (i)–(iii) holds for all ε ≤ ε₀(1.47):
- In (i), each denominator increases as ε decreases.
- δ is decreasing in e, so δ(e) ≥ δ(ε₀(1.47)) > 0.
- Γ's integrand (·)₊ ≥ 0 at every e. Each member of Γ_g's min, 2log(ε₀/e) + 1/δ(e), is increasing in ε₀. As ε₀ ↓ 0 the min stays finite, because the member at t = 1 is 1/δ(ε₀) ≤ 1/δ(ε₀(1.47)).
- The r8b/arb206 loop monotonicity in (n₀, n₁, LkJ, m₂, a) is 206 §1c. Referee 253 noted that it is cited rather than reproved here. That is unchanged.

Arb cross-check: `phik.py` with PPL_D = 0.001,1.47 encloses κ over the whole range with no monotonicity assumption, and its upper bound equals the D = 1.47 value. ∎

This closes Referee 272 R5. 272 §5's "no lower bound on D" now holds for the deficit momentum D − δD_R ≈ D − 0.028 below 1.36, subject to the A-consistency row-definition condition of 272 §5, which is unchanged.

## 4. Summary
| item | result | status |
|---|---|---|
| φ → k factor | κ ≤ 1.2666 (R₀ 300), 1.3042 (250), 1.3602 (200); w-weight | **PROVED** (arb) |
| sharp factor ≤ 1.033 | H weight, float Galerkin | IND (unchanged) |
| loop at R₀ 300 with rigorous κ | 0.302 (< 1) | CLOSED (float on arb), stand-in rows |
| Lemma M on (0, 1.47] | proved; arb interval check on κ | **PROVED** |
| G′ component of k in the chain's c_d | flagged | OPEN (referee) |
| Z2_00 / Y with b0_A 15.95 | not rerun | owed |

## Referee (v62)
**ACCEPTED_WITH_NOTES.**
- κ derivation: correct. k = φ − εT₀φ gives Lφ = Lk + εLT₀φ. The cited input is the first summand of a_g in agrp_r8c_Dint (l.249), and 272 R4 already checked that it is a ratio to ‖Lk‖_w. So ‖Lφ‖ ≤ κ‖Lk‖ follows from the triangle inequality. Applying the gap bounds to φ (odd, flux-free) is legitimate. κ increases in ε, so ε₀ is the worst case. Lemma M (extended) is accepted: D enters only through ε₀ and the three listed facts hold.
- **Flux flag: a real issue, now an OPEN item.** The chain's d₂ (agrp_r8c_Dint l.278–279) uses ‖k′‖ ≤ s1g‖Lk‖, which is the gap bound applied to **k**. The doc shows ∫η·T̃G⁽³⁾ ≠ 0, so k is not flux-free in general. The gap g is only valid on the odd flux-free class, so that bound is not justified as written. Cheap repair: ‖k′‖ ≤ ‖φ′‖ + ε‖(T₀φ)′‖ ≤ (κ·s1g + ε·c_T′κ/g)‖Lk‖. This needs a bound c_T′ on ‖(T₀φ)′‖/‖φ‖_w. An alternative is to show that d₂'s k′ only enters paired against flux-free test functions. Until one of these is done, d₂ and the loop at 0.302 are REDUCED, not CLOSED.
- Owed: b0_A at 15.95 must be propagated into Z2_00 and Y.

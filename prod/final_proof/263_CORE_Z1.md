# 263 — Core-diagonal Z1_Mr (255 §1.3, reading (B)): which part of f₀ enters, the rows, and whether the core closes

Parameters: ν = 2/65, R₀ = 200, e₀ = R₀^{−½} = 0.0707107, D ∈ [1.36, 1.47] (253), core (λ₀, R) = (0.98, 7) (253 §4), C² cut convention (not touched here: no χ enters).
Inputs: 255 §1.3 + Referee R3; 234 §1 (f_D, τ-sups); 246 §§1–5 (Lemma SR, flux-matched remainder); 248 §2–3 (B₀, κ_d); 253 §3–4 (R = 7 chain, loop); 254 §1–2 (w_R); A_ROUND4 l.331–400 (T~, G~), l.1807–1815 (M[f₀] terms).
Scripts (scratchpad `a263/`, OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077; each < 1 min):
- `fdag.py`: rows of f_D − A·G (mpmath, η-grid to 50; IND).
- `zsweep.sh D a CT T z…`: arb206 loop (a253 copy, recomputed ent) with an added core contraction z, in two readings (§3.2). arb, point D.
- `z1mr.py`: assembly of Z1_Mr (float).
- r8c reruns: `PPL_D=<D> python3 re65/agrp_r8c_Dint.py 0.98 7`, and `CFG="0.98 7" bash a253/sweep2.sh 1.36 1.47`.

## 1. What part of f₀ enters Z1_Mr. Status: **PROVED (algebra)**. Only A·G drops out: **not** f_D, and **not** 254's data part

### 1.1 Linearity
M[f]k (A_ROUND4 l.1807) = e^{−τ/2}{ −(f-terms)k + f ∂_τk + (∫₀^η ∂_τf) ∂_ηk }. It is **linear in the coefficient f**, so M[f₀] − M[g] = M[f₀ − g] exactly, for any g.

### 1.2 What the core block contains exactly
- r8c's core operator is L_c = OU + ε₀e^{−τ/2}(T~, G~). T~ = dT₀d^{−1} and G~ are built from **G(η) = e^{−η²/4}** with amplitude A = D/√(4πν) (l.331–400).
- So the block contains **M[A·G] exactly**. It does not contain M[f_D]:
  - f_D = D√x Φ is the Oseenlet;
  - A·G is its τ → ∞ limit (234 §1).
- Hence, exactly:

  **M_r := M[f₀] − M[A G] = M[f_D − A G] + M[f_r].**

### 1.3 Can f_D itself be "built in exactly"?
- Only if the core inverse is certified for the τ-dependent coefficient f_D. r8c certifies the autonomous-profile family ε(τ)·T~ and nothing more. No such chain exists.
- It is not needed. f_D − A G is explicit and negligible (`fdag.py`, IND; exact closed form, so arb is routine):

| X | sup\|f_D − AG\| | sup\|∂_η(f_D − AG)\| | sup\|η(f_D − AG)\| | ∫₀^η ∂_τ (234) |
|---|---|---|---|---|
| 200 | 5.25e-5 A | 7.20e-5 A | 1.53e-4 A | 8.6e-5 A |
| 400 / 800 | halves per doubling | | | |

- At D = 1.47: 1.2e-4, 1.7e-4 and 2.0e-4 in f-units. **Answer to the key question:** the drag Oseenlet drops out of Z1_Mr up to ≤ 2e-4 in each row. Building it in exactly or treating it perturbatively is the same thing to 4 digits.

### 1.4 254's split does **not** remove the data part
- Z1 is ‖A†DF(x̄) − I‖. DF(x̄) contains M[f₀[x̄]] for the **whole** f₀ of x̄.
- Moving the Reynolds response w_R into x̄ (254 §2) changes **Y**: q_R leaves the residual. It does not change **DF(x̄)**. The data part of f_r is still a coefficient of M.
- It leaves Z1_Mr only if A†'s core block is certified with M[f_r^{data}] inside it. The same obstruction as §1.3 applies, except that here the coefficient is **not** small.
- Size check (246 §0.4, §3): data part ≤ ⅓ of f_r in F-rows. So even a free removal would leave the trace/history part, which dominates.

**Theorem-level statement.** For any A† whose core block is r8c's L_c^{−1}:

  Z1_Mr ≤ e₀[(F₀ʳ + F₁ʳ)Γ + B₀ʳΓ_g + F₀ʳC_∂τ],

with rows of **g := (f_D − AG) + f_r**, where f_r = data part + trace part, both in:
- F₀ʳ = sup|g| and F₁ʳ = sup|∂_ηg|;
- B₀ʳ = sup_{τ,η∈ℝ}|∫₀^η ∂_τg| (all η: the core is the whole line, and 248's |η| ≥ η_b restriction does not apply);
- A·G contributes nothing to B₀ (it has no τ-part).

The formula is taken from 255 §1.3 (referee-accepted as bookkeeping) and is not re-derived term by term here. Status: **REDUCED** as a bound; the decomposition is **PROVED**.

## 2. Rows and constants

### 2.1 f_r rows. Status: **IND** (R = 100 stand-in); **POD** at x ≥ 200
| row | E (246 §4, flux-matched, max r ≥ 60) | RS (246 §5 rigorous structure, IND inputs, D 1.4557) | source |
|---|---|---|---|
| F₀ʳ | 0.382 | 3.43 − 2.341 = 1.09 | 246 table §4 / §5 minus A |
| F₁ʳ | 0.425 | 2.65 − 1.004 = 1.65 | same |
| B₀ʳ | **1.334** (234, all η; the f_D part 2e-4 is negligible) | not measured. Planning: 1.334 × (F₀τ ratio 3.85/0.65) ≈ 7.9 | 234 / 248 §2 |

- B₀ comes **entirely** from f_r. Subtracting A G or f_D removes nothing from it.
- On the stand-in (r 60–95) the f_r rows are not converged in N (×1.5–2, 246 §3).
  - At x ≥ 200 they should be smaller, because the street decays. No number exists yet.
  - **POD:** `slice246.py` / `rem234.py` on the R = 200 exterior march (242 trace242.py), plus a B₀ row:
    `OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 python3 <scratch>/a234/rem234.py db_orbit_R200_<grid>.npz <F_tr> 150 180 195`
    using F_tr from `flux246.py`, i.e. flux-matched. Report sup|∫₀^η ∂_τ f_r| over **all** η.

### 2.2 C_∂τ. Status: **REDUCED** (value = chain m₂, arb; norm compatibility OPEN)
- The ∂_τk that the core controls is r8c's m₂ = c_τ·LkJ + 1/q_e (`b0A`, l.244). It is window-L² in τ, not sup (A_ROUND4 l.1813).
- Planning: **C_∂τ = m₂** = 11.208 (D 1.36), 14.368 [interval 14.422] (D 1.47).
- OPEN: Γ's data class is sup_τ L²_w, while f_r∂_τk is only window-L². Either a window-data lemma is needed, or the f_r∂_τ term must be moved into the ∂_τ coefficient (κ = 1 + e^{−τ/2}(AG + g), the variable-κ lemma, 255 (b′), OPEN).
  - On the κ route, the cost is a constant inflation of about (1 + ε)/(1 − ε), with ε = e₀F₀ʳ = 0.027 (E), i.e. **≈ 1.055**, instead of the additive term.

### 2.3 Γ, Γ_g at core (0.98, 7). Status: **CLOSED (arb)** (r8c_Dint reruns this doc)
| D | ε₀C_T̃^w | Γ | Γ_g | a_g + d₂ | Γ₁ | m₂ | b0_A | BS loop (recomputed ent) |
|---|---|---|---|---|---|---|---|---|
| 1.36 | 0.3864 | 1.6993 | 3.7497 | 0.5359 + 0.00515 | 2.2162 | 11.208 | 16.566 | 0.6195 |
| 1.47 | 0.4176 | 1.7778 | 4.0749 [**4.2910** interval, 253] | 0.6004 + 0.00532 | 2.5802 | 14.368 | 20.449 | 0.9383 [0.9409] |

## 3. Z1_Mr and whether the core closes

### 3.1 Assembly (`z1mr.py`; e₀ = 0.07071; f_D − AG added; Γ_g at 1.47 = interval 4.2910)
| scenario | D | Γ-term e₀(F₀+F₁)Γ | Γ_g-term e₀B₀Γ_g | ∂_τ-term e₀F₀m₂ | **Z1_Mr** | without the ∂_τ term |
|---|---|---|---|---|---|---|
| E (IND) | 1.36 | 0.097 | 0.354 | 0.303 | **0.754** | 0.451 |
| E (IND) | 1.47 | 0.102 | 0.405 | 0.390 | **0.896** | 0.506 |
| E with B₀ halved (guess for x ≥ 200) | 1.47 | 0.102 | 0.202 | 0.390 | 0.694 | 0.304 |
| RS (rigorous structure, B₀ planning) | 1.47 | 0.345 | 2.40 | 1.11 | **3.85** | 2.74 |
| check: total-f₀ rows (255 planning) | 1.47 | 0.527 | 0.405 | 2.79 | 3.73 | 0.932 |

- Removing A·G cuts only the Γ-term, by a factor of 5 (0.53 → 0.10).
- **B₀ and the ∂_τ term do not shrink.** A G has no τ-dependence, so both terms were already pure f_r.
- 255's 0.886 omitted the ∂_τ term. With total rows it would have been 3.7.
- The binding rows are **B₀ʳ** (drift) and **F₀ʳ·C_∂τ**.

### 3.2 What Z1_Mr may be: tolerance of the existing chain. Status: **CLOSED (arb, point D)** for the tolerance curve
Z1_Mr does not stand alone. It inflates every core constant. How it inserts into r8c is **not settled** (OPEN, see (J) and (S)), so both readings were run (`zsweep.sh`, arb206 with recomputed ent; z = 0 reproduces 0.9383 / 0.6195):
- **(J) joint:** z joins the core contraction, a → a_g + d₂ + z, and G_w, n₀, n₁, LkJ, m₂ are recomputed. This is the natural reading if M_r is absorbed at the level where Γ and Γ_g live (the same level as a_g).
- **(S) sequential:** Neumann on top of the full core inverse. n₀, n₁, LkJ and m₂ get ×1/(1 − z), and a is fixed.

| D | loop at z = 0 | (J): loop < 1 iff z < | (J) also needs a_g + d₂ + z < 1: z < | (S): loop < 1 iff z < |
|---|---|---|---|---|
| 1.36 | 0.6195 | **≈ 0.11** (z 0.10 → 0.934; 0.15 → 1.258) | 0.459 | **≈ 0.32** (0.30 → 0.947; 0.50 → 1.448) |
| 1.47 | 0.9383 | **0.0135** (0.013 → 0.9975; 0.014 → 1.0024) | 0.394 | **0.051** (0.050 → 0.9987; 0.051 → 0.99996) |

- The loop's margin of 0.059 at D = 1.47 tolerates **Z1_Mr ≤ 0.0135 (J) / 0.051 (S)**. The loop is superlinear (253 R2), so this is far below "Z1 < 1".
- The Γ_g-term alone requires **B₀ʳ < 0.044 (J) / 0.168 (S)** at D = 1.47, and < 0.19 / 1.2 at D = 1.36.
  - The IND value 1.334 is **×8–30 too large** at D = 1.47.
  - The ∂_τ-term alone (0.39, or ×1.055 on the κ route ≈ the whole (S) budget) is also over budget.

### 3.3 Verdict
| end | Z1_Mr (E, IND) | allowed (J / S) | core closes? |
|---|---|---|---|
| D = 1.36 | 0.754 (0.451 without ∂_τ) | 0.11 / 0.32 | **NO** (×2.4–7) |
| D = 1.47 | 0.896 (0.506 without ∂_τ) | 0.0135 / 0.051 | **NO** (×18–66) |

- Z1_Mr < 1 holds on the E rows (0.75 / 0.90), but with no usable margin. **The criterion that decides is the loop tolerance, and that fails by a factor of 2–66.**
- In reading (J), a_g + d₂ + Z1_Mr = 1.11 > 1 at D = 1.47. The core Neumann itself fails there.
- Status: **FAILS at the IND level with the current structure (reading (B) + r8c core + Neumann for M[f_r]).** Not proved to fail: the rows are stand-in IND, and x ≥ 200 rows are POD. But closing would need B₀ʳ smaller than its stand-in value by ≳ 8× **and** C_∂τ·F₀ʳ smaller by ≳ 8×, both at D = 1.47. A decaying street is not expected to give that at R₀ = 200.

## 4. What would change the verdict (levers, none executed)
1. **Fold M[f_r] into r8c's own Grönwall, not a Neumann.**
   - r8c handles ε(τ)T~ through the exponent ∫₀^{ε₀}2(c₂ − g(1−k)/e)₊de (253 Lemma M), with the e^{−τ/2} decay used inside the integral.
   - M[f_r] also carries e^{−τ/2}. Added to c₂ (zero-order and ∂_τ parts) and to the drift, it would enter as an exponent, not as 1/(1 − Z1).
   - It is not known whether r8c's C3 structure admits a τ-dependent, non-Hermite-diagonal coefficient. **OPEN, most promising.**
2. **Weighted drift row.** B₀ʳ as a sup multiplier on ‖∂_ηk‖_w is crude:
   - b(η) = ∫₀^η ∂_τf_r → 0 as |η| → ∞ (flux conservation + evenness, 248 §2);
   - a pairing ‖b·w^{½}∂_ηk‖ with an η-localised Γ_g could reduce the constant.
   - Needs a new r8c output (localised gradient constant). OPEN.
3. **Certified computed core inverse** with f_r as coefficient (Galerkin in (τ, η), pod-scale): this removes M[f_r] from Z1 entirely. It needs f_r certified on x ≥ 200 first (POD, 246 §2.2). Heavy.
4. **Larger R₀.** e₀ ∝ R₀^{−½} and the f_r rows decay. But 219 found larger R₀ "not worth it" for other reasons, and the whole group-A chain would move. Not pursued.
5. **The κ route for the ∂_τ term** (255 (b′) lemma). It turns 0.39 into a ×1.055 inflation, which is ≈ the entire (S) budget at D = 1.47. Useful only together with 1–3.

## Summary
| item | result | status |
|---|---|---|
| 1 which f₀ enters Z1_Mr | M_r = M[f_D − AG] + M[f_r] exactly (M linear; the core holds M[A G], not M[f_D]). f_D − AG ≤ 5.3e-5 A / 7.2e-5 A / 8.6e-5 A (F₀/F₁/B₀) ⇒ the drag Oseenlet drops out. 254's w_R split moves q_R out of **Y**, **not** out of Z1: the data part of f_r stays in M | **PROVED** (algebra); f_D−AG rows IND (closed form, arb routine) |
| 2 rows | f_r: F₀ʳ 0.382, F₁ʳ 0.425, B₀ʳ 1.334 (E, IND); RS 1.09 / 1.65 / ~7.9. C_∂τ = m₂ 11.21 / 14.42. Γ 1.699 / 1.778, Γ_g 3.750 / 4.291 (D 1.36 / 1.47, R 7) | rows **IND**, x ≥ 200 **POD**; Γ's **CLOSED (arb)**; C_∂τ norm compatibility **OPEN** |
| 3 Z1_Mr | E: **0.754 (D 1.36) / 0.896 (D 1.47)**; without ∂_τ 0.45 / 0.51; RS 3.3 / 3.9. Loop tolerance (arb): z < 0.11 / 0.0135 (J), 0.32 / 0.051 (S) | **FAILS (IND)**, by ×2.4–7 at D 1.36 and ×18–66 at 1.47. Binding rows: B₀ʳ (needs < 0.044–0.17 at D 1.47) and F₀ʳC_∂τ |

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 263/264
(Hostile referee; same section appended to 263 and 264. Scripts rerun: `a264/z1fb.py` at D 1.47, R₀ 200/400/430 — reproduces every 264 number used below.)

**R1. 263 vs 264 are the same quantity; no real disagreement.** Both define Z1_Mr = e₀[(F₀+F₁)Γ + B₀Γ_g + F₀C_∂τ] with coefficient f₀ − AG. Differences are inputs only:
| | config | rows F₀/F₁/B₀ | Γ_g (D 1.47) | no-∂τ Z1_Mr | ∂τ term (C_∂τ = m₂ ≈ 14.4) | total |
|---|---|---|---|---|---|---|
| 263 | (0.98, 7) | 0.382/0.425/1.334 (246 flux-matched) | 4.29 (interval) | 0.506 | 0.390 | 0.896 |
| 264 | (0.95, 6) | 0.55/0.51/1.33 (234) | 4.39 | 0.546 | 0.039·m₂ ≈ 0.56 (m₂ of (0.95,6) is larger still) | **≈ 1.1** |
264's 0.51–0.55 is **not** an improvement on 263; it is 263's "without ∂τ" column on worse rows and the looser config. With the ∂τ term, 264's rows give Z1_Mr > 1 at D 1.47. 264 §0's "0.886 → 0.51" gain is real only for the Γ-term (both docs agree B₀ and ∂τ terms are pure f_r).

**R2. 264's premise T̃ ≡ Q(AG,·) with all pieces: CONFIRMED by reading (not a line-by-line arb check).** agrp_phi.py / A_ROUND4 l.371–377: the chain linearises (I − εT₀)f_τ = Lf − εGf, so after d: (I − εT̃)φ_τ = L_φφ − εG̃φ. The ∂τ-coefficient piece at AG **is** εT̃ (on the left), the zero-order piece is G̃, and the drift piece ∫₀^η∂_τ(AG) ≡ 0. Nothing A-sized leaks back into M_r. Status: CLOSED (structural), the §0 identification stands.

**R3. C_∂τ = m₂.** Right order, wrong space as written. f_r∂_τk is not bounded on sup_τL²_w (∂_τ unbounded); the only meaningful Neumann is right-preconditioned, ‖M_r L_c⁻¹h‖ ≤ e₀F₀·m₂‖h‖, and m₂ bounds ∂_τL_c⁻¹h only in window-L². So C_∂τ = m₂ is correct **iff** the data norm is window-L² — 263's OPEN flag is correct and binding. Neither doc may drop this term; 264 §2's R₀ table omits it throughout (see R5).

**R4. Joint vs sequential.** A Neumann series (I + L_c⁻¹M_r)⁻¹L_c⁻¹ **is** reading (S) by definition; (J) is the "fold into Grönwall" lever (263 §4.1 = 264 (a)), not a Neumann. So the relevant tolerance for the current structure is (S): **z < 0.051 at D 1.47, 0.32 at D 1.36**. Caveat against 263: (S) as run scales n₀, n₁, LkJ, m₂ by the level-1 1/(1−z). Level-2 quantities (Γ₁, m₂) need Z1_Mr measured in the level-2/∂τ norms, which is ≥ the level-1 value (M_r has a ∂τ and a drift piece). So 0.051 is an **upper** bound on the tolerance; the truth is tighter. Either way, 0.75–1.1 vs ≤ 0.05 at D 1.47: fails by ≥ ×15.

**R5. 264(b) spot-check.** Reproduced exactly: R₀ 400, D 1.47 base Γ₁ 1.7172, b0_A 13.116, Z1_Mr (no ∂τ) f_r 0.283 / all-f₀ 0.517; R₀ 430 all-f₀ 0.487 (so "≥ 430" OK). But: (i) all numbers exclude the ∂τ term (at R₀ 400 ≈ e₀F₀m₂(400) with e₀ = 0.05; m₂(400) not computed — must be); (ii) "Z1_Mr < 0.5" is the wrong target — the target is the (S) loop tolerance at the new R₀, which was not computed (loop at R₀ 400 not rerun; b0_A 13.1 < 16.6 suggests a larger margin, unquantified). The "(b) repairs every constant" claim is CLOSED only as scaling of the A-constants, rows held fixed; everything interior is POD.

**R6. 264(c) diagonal argument. ACCEPTED** with one correction: the Perron bound applies to the nonnegative block **bound** matrix; it shows no scaling of *that bound* helps, not that the true operator norm can't be smaller. Conclusion (drop (c)) stands; τ-weight = (a) is correct.

**Verdict.** Core Z1 with Neumann at R₀ = 200 is **FATAL at the IND level** (not proved fatal: rows are R = 100 stand-in). Needed at D 1.47: Z1_Mr ≲ 0.05 (upper bound); have 0.90 (263 rows) – 1.1 (264 rows), ∂τ term alone 0.39–0.56 ≫ budget. No plausible x ≥ 200 row decay gives ×15–20.
**Recommended route:** (1) abandon Neumann for M_r; (2) primary = 263 §4.1 / 264 (a) Grönwall absorption **combined with** (b) R₀ ≈ 400: (a)+(b) f_r at D 1.47 gives Γ₁ 2.27, b0_A 17.9 (reproduced) — rerun the r8b/r8c loop with the absorbed a at R₀ 400 before anything else (light, arb); (3) settle the κ-route/window-L² lemma for the ∂τ piece (needed by (a) too, since c₁ uses F₀τ); (4) POD: f_r rows on R = 200 orbit (rem234.py) and an R = 400 orbit. (a) alone at R₀ = 200: reject (Γ₁ 6.95, b0_A 68.0, reproduced).

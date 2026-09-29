# 112 — Ring couplings z_{e→c}, z_{c→e} of the 105 parametrix, and the low-k loop

2026-09-28, round v22/v23. Inputs: ROUND_V22_CONTEXT; 105 (parametrix, Lemma 105-E/P, §5.2–5.3); 106 + `scripts/px_*.py` (kernel, calibration); 83 (SPLIT norm, `extnorm_choice.json`); 99 (C_TA); 103 (Thm 103-1); REFEREE "105/106".
New scripts: `scripts/rc_ring.py` → `rc_ring.log/.json` (≈ 3.5 min, float), `scripts/rc_loop.py` → `rc_loop.log` (< 1 s). **No other file edited; 02 not edited.**
Labels: PROVED / IND (float, indicative) / OPEN / REQUIREMENT.

**Naming.** The task's "z_ec (exterior→core)" is 105's table entry z_ce, and vice versa. To avoid the clash this file writes arrows:
- **X := E_{e→c}**: exterior data → exterior inverse → cut commutator on S₂ = [ρ₀, ρ₀′] → lands in Y_c.
- **Y := E_{c→e}**: core data → C → cut commutator on S₁ = [ρ_c′, ρ_c] → lands in Y_e (its L²(𝒪) part).

## 0. Verdict

1. **Explicit forms [PROVED]** (§2–§3).
   - Wake-corrected exterior reference L_w = L_ext + χ_wB_w, with χ_w switching on inside the data band [ρ_a, ρ_b]. Then
     - E_{e→c} = [L,χ₂]^ψu₂ + p₂∇χ₂ + χ₂(1−χ_w)B_wu₂;
     - E_{c→e} = [L,χ₁]^ψu₁ + p₁∇χ₁;
     - the wake block E_ee is absorbed into the factor (1−w)⁻¹.
   - Only ∇u is needed on the rings, not ∇²u. This corrects 105 §4; REG-𝒪 becomes H¹.
   - Pressure costs (1.5/ℓ)·P_ℓ·(multipole gap ratio). That is ≈ 0.35–0.5, against 105's 1 + 2π.
2. **The plain 2×2 Perron condition of 105 §5.2 FAILS at every k and every layout scanned (IND).** z_{c→e}·z_{e→c} ≥ 1.7 at best (k = 16), 3.9 at k = 4 and 29 at k = 1. The reason is that X must accept *all* Y_e data, including data next to S₂.
3. **The loop that matters is the core composite Π_c := ‖XY‖_{Y_c→Y_c}. It is < 1 for k ≥ 1, but only with R₂ = 10⁴, i.e. R₂/R₁ ≥ 200 (IND).**

   | k | Π_c (w = 0) | layout |
   |---|---|---|
   | 1 | 0.15 | (20, 10⁴) |
   | 2 | 0.12 | (20, 10⁴) |
   | 4 | 0.10 | (20, 10⁴) |
   | 8 | 0.09 | (20, 10⁴) |
   | 16 | 0.08 | (20, 10⁴) |

   - At R₂ = 10³, Π_c ≥ 1 for k ≤ 2. For k ≥ 4 it is 0.65–0.75 at R₁ = 20, but ≥ 2 at R₁ = 50.
   - At R₂ ≤ 200 it fails at every k.
   - It closes through the odd-order parametrix A₃ = A(I − E + E²) (Lemma 112-L), whose error Perron is ≤ Π_c·√(z_{c→e}z_{e→c}): 0.22 at k = 4, 1.06 at k = 1 (so k = 1 needs A₅).
4. **k = 0 FAILS in any L²-based Y_c: Π_c ≈ 6e3–2e4 (IND), and the scaling is intrinsic (§6).** A weighted k = 0 core data norm is REQUIRED.
5. **The high-k gluing is NOT exponentially small; this corrects 105 §6.2.** The pressure and the Leray-potential velocity are instantaneous. That gives a k-independent floor z_{c→e} ≈ 0.72–0.93, set by the pressure term plus the ikΩψ term.
6. **Wake parametrisation** (t := w/(1−w), w from 110/111): Π_c(w) = a·[(b_S1 + cw_S1) + t·(b_loc + cw_loc)].
   - Π_c < 1 needs **w < 0.017 (k=1), 0.07 (k=2), 0.15 (k=4), 0.23 (k=8), 0.30 (k=16)** at (20, 10⁴).
   - Putting the wake into the reference on S₂ itself (χ_w = χ₂) is worse by ×10–100, so it is rejected (§2.2).
7. **Minimal missing inputs:**
   - (i) w_k from 110/111 at χ_w as specified, measured with λ_𝒪 ≤ λ* (table §5);
   - (ii) the true C in place of the proxy (wall, BC at R₂; its pressure is not purely decaying multipole);
   - (iii) the k = 0 weighted core norm and the loop recomputed in it;
   - (iv) the extension constant K_Y ≈ 4.4–5.2 (Lemma 112-Y; crude), which multiplies Π_c.
   - With (iv) at its crude value, k = 1, 2 are marginal.

## 1. Set-up (from 105, unchanged except where stated)

**Radii and cut-offs.**
- Radii: ρ₀ = R₁ < ρ₀′ < ρ_a < ρ_b < ρ_c′ < ρ_c = R₂. Here R₂ is the outer end of the core cut; D₂ must extend beyond it (105 Y-blend).
- Log layouts, with L := ln(R₂/R₁):
  - "equal": rings, gaps and the middle band each L/5;
  - "wide": rings 0.3L, gaps 0.15L, middle band 0.1L.
- Ring log-width ℓ := ln(ρ_out/ρ_in).
- Cut-offs are smoothstep in t = ln(r/ρ_in)/ℓ, so sup r|∂_rχ| = 1.5/ℓ.

**Pieces.**
- u₁ = C(χ̃₁y). In the numerics C is a **proxy**: whole-plane Oseen about e₁, data on 1 ≤ r ≤ ρ_b (106's proxy; no wall).
- u₂ = X̂(χ̃₂y), with X the whole-plane Oseen inverse about e₁ (12/07) and X̂ as in §2.
- λ = ikΩ̄, Ω̄ = 0.436271, ν = 2/65.

**Norms.**
- Y_c is the per-harmonic L²(D₂) norm after the Leray projection P_{D₂}. Since ‖P·‖ ≤ ‖·‖, outputs are bounded by L². Inputs: see Lemma 112-Y.
- Y_e is 105's inf-norm: 12's flux class (sup W²|G|) ⊕ Ω-class (sup W|m|, k ≠ 0) ⊕ λ_𝒪‖·‖_{L²(𝒪)}.
- Harmonic weights are taken identical on both sides (83: r_c = 1), so the analysis is per k.

## 2. Wake-corrected exterior reference

### 2.1 Lemma 112-W [PROVED]
**Statement.** Let χ_w be radial with χ_w = 0 on r ≤ ρ_a and χ_w = 1 on r ≥ ρ_b. Put L_w := L_ext + χ_wB_w, with B_w = L − L_ext = ((Ū−e₁)·∇) + (·∇)Ū. Suppose the wake factor T_w := χ_wB_wX satisfies w := ‖T_w‖_{Y_e→Y_e} < 1 (or 110/111 give X̂ := L_w⁻¹ directly, with ω := ‖χ_wB_wX̂‖). Then X̂ = X(I + T_w)⁻¹, and for u₂ = X̂χ̃₂y:

  u₂ = X g,  g = χ̃₂y + h,  supp g ⊂ {r ≥ ρ_a},  ‖h‖_{Y_e} ≤ t‖χ̃₂y‖_{Y_e},  t = w/(1−w) (or ω),

  L𝒞_{χ₂}u₂ = χ̃₂y + **[L,χ₂]^ψu₂ + p₂∇χ₂ + χ₂(1−χ_w)B_wu₂**  (mod gradients).

*Proof.*
1. L_w u₂ = χ̃₂y − ∇p₂ on ℝ². Note χ_w = 0 near the body, so B_w is only used where Ū is defined.
2. Hence Lu₂ = L_wu₂ + (1−χ_w)B_wu₂.
3. L𝒞_{χ₂}u₂ = χ₂Lu₂ + [L,χ₂]^ψu₂, and χ₂χ̃₂ = χ̃₂. The pressure is handled by Lemma 105-P.
4. For the support: g = χ̃₂y − T_wg, and supp T_wg ⊂ supp χ_w ⊂ {r ≥ ρ_a}. ∎

**Consequences.**
- The 105 wake block w_ee disappears from E. It moves into ‖X̂‖ ≤ ‖X‖/(1−w).
- A local remnant R_w := χ₂(1−χ_w)B_wu₂ is left, supported on [ρ₀, ρ_b].
- R_w lies in the Y_c region on [ρ₀, ρ_a]. On [ρ_a, ρ_b] it is split by χ̃₁/χ̃₂; its χ̃₂-part is a small exterior-diagonal term.
- **Every datum X̂ ever sees stays at distance ≥ g₂ = ρ_a − ρ₀′ from S₂.** This is the point of the construction.

### 2.2 Rejected variant (χ_w = χ₂)
With χ_w = χ₂ the remnant is only χ₂(1−χ₂)B_wu₂ on S₂, but h then lives on S₂ itself. The ungapped transmission bn_loc = 23–130 (rc_ring.log) makes Π_c < 1 need w ≲ 0.005–0.02 at every k. **Not adopted.** 110/111 must therefore produce the inverse of L_w **with χ_w switched on in [ρ_a, ρ_b]**, not on S₂.

## 3. Ring commutator: pointwise and L² bounds

### 3.1 Lemma 112-C (pointwise) [PROVED]
**Statement.** For u = ∇^⊥ψ, 𝒞_χu = ∇^⊥(χψ), and radial χ:

  [L,χ]^ψu = (Ū·∇χ)u + λψ∇^⊥χ + (Ū·∇ψ)∇^⊥χ + ψ(Ū·∇)∇^⊥χ + (ψ∇^⊥χ·∇)Ū − ν[2(∇χ·∇)u + (Δχ)u + ω∇^⊥χ + 2(∇ψ·∇)∇^⊥χ + ψ∇^⊥Δχ].

Hence |[L,χ]^ψu| ≤ c_u|u| + c_g|∇u| + c_ψ|ψ|, with
- c_u = 2|Ū||χ′| + ν|Δχ| + 2ν|∇²χ|;
- c_g = (2+√2)ν|χ′|;
- c_ψ = |k|Ω̄|χ′| + |Ū||∇²χ| + |∇Ū||χ′| + ν|∇Δχ|.

*Proof.* Expand L(∇^⊥(χψ)) − χLu term by term:
- Δ(ψ∇^⊥χ) = ω∇^⊥χ + 2(∇ψ·∇)∇^⊥χ + ψ∇^⊥Δχ, with |∇ψ| = |u| and |ω| ≤ √2|∇u|_F.
- The advection and reaction terms follow from (Ū·∇)(χu + ψ∇^⊥χ) − χ(Ū·∇)u. ∎

**Correction to 105 §4.** No ∇²u appears, so REG-𝒪 needs only H¹ interior regularity. 105's |∇²u| term came from counting Δ(ψ∇^⊥χ) as ∇²ψ·∇χ (∇²ψ ~ ∇u, not ∇²u).

The wake remnant on [ρ₀, ρ_b] has the same form, with c_u = |∇Ū|, c_g = |Ū−e₁|, and no ψ or pressure term.

### 3.2 Lemma 112-Ψ (conformal Poincaré) [PROVED]
**Statement.** Let S = {ρ_in < r < ρ_out}, ℓ = ln(ρ_out/ρ_in), and c_S(ψ) := the mean of ψ in the measure ds dθ (s = ln r). Then

  ‖(ψ − c_S)/r‖_{L²(S)} ≤ P_ℓ‖∇ψ‖_{L²(S)} = P_ℓ‖u‖_{L²(S)},  P_ℓ = max(1, ℓ/π).

*Proof.*
1. With dx = r²ds dθ and r²|∇ψ|² = ψ_s² + ψ_θ², the claim is Neumann–periodic Poincaré on [0,ℓ] × 𝕋.
2. The first eigenvalue there is min(1, π²/ℓ²). ∎

**Gauge change (REQUIREMENT on 105 §1).** The ψ-gauge of each cut is ψ ↦ ψ − c_S(ψ) on its own ring. It is linear, so 𝒞_χ stays linear. This replaces 105's per-mode gauge |ψ_m| ≤ (ρ/|m|)|u_r|, which is not an L² statement.

With this gauge, ‖c_ψψ‖_{L²(S)} ≤ sup_S(r c_ψ)·P_ℓ‖u‖_{L²(S)}.

### 3.3 Lemma 112-P (pressure) [PROVED; (iii) for the proxy only]
(i) ‖(p − c)∇χ‖_{L²(S)} ≤ (1.5/ℓ)P_ℓ‖∇p‖_{L²(S)}. *Proof:* Lemma 112-Ψ applied to p, with sup r|χ′| = 1.5/ℓ.

(ii) **Exterior.** X's pressure has ∇p = Qf (Q = I − Leray), so ‖∇p‖_{L²(ℝ²)} ≤ ‖f‖.
- For data f supported in r ≥ ρ_a, p is harmonic in r < ρ_a, with modes r^{|m|}.
- The m = 0 mode has no gradient.
- Hence ‖∇p‖_{L²(r<ρ₀′)} ≤ (ρ₀′/ρ_a)‖f‖.

(iii) **Core proxy, data in r ≤ ρ_b.**
- p is harmonic in r > ρ_b.
- There is no log mode: ∮∂_rp = ∫∇·f = 0.
- Hence ‖∇p‖_{L²(r>ρ_c′)} ≤ (ρ_b/ρ_c′)‖f‖.
- For the true C (Dirichlet or DtN at the D₂ edge) growing modes r^{|m|} appear. Their size is OPEN, but small if the D₂ edge is ≫ ρ_c.

**Pressure cost.** Min over the gapped Schur bound, 1, and the gap ratio, times (1.5/ℓ)P_ℓ: **≈ 0.35–0.5** at the chosen layouts. This replaces M_χ ≤ 1 + 2π (105-P) in the ring blocks.

### 3.4 Lemma 112-Y (Y_c input norm: extension constant) [PROVED form]
**Problem.** ‖·‖_{Y_c} = ‖P_{D₂}·‖ = inf_{q∈H¹(D₂)}‖· − ∇q‖. The minimiser need not be supported in r ≤ ρ_b, but a is computed for data supported there.

**Statement.** For g = P_{D₂}(χ̃₁y), g = ∇φ on r > ρ_b with φ harmonic. Take the representative f := g − ∇((φ − c)(1 − η)), where η = 1 on r ≤ ρ_b and η = 0 on r ≥ ρ_b e^{ℓ′}. Then f ≡ χ̃₁y mod ∇H¹, supp f ⊂ {r ≤ ρ_b e^{ℓ′}}, and

  ‖f‖ ≤ K_Y‖g‖,  K_Y = 2 + (1.5/ℓ′)P_{ℓ′}  (Lemma 112-Ψ for φ).

So a_{Y_c} ≤ K_Y·a(ρ_b ↦ ρ_b e^{ℓ′}).
- With ℓ′ = half the gap g₁: K_Y ≈ 4.4 (equal layout, R₂/R₁ = 500) and ≈ 5.2 (wide).
- K_Y is crude: it is triangle inequalities and sup-Poincaré. It is **NOT applied** in the tables of §5; see self-referee R3.
- The exterior side has no such issue: Y_e is an inf-norm, and E is well defined on the quotient (105 R3). Any representative gives an upper bound.

## 4. The blocks, explicitly

**Core→ext.** E_{c→e}y = [L,χ₁]^ψu₁ + p₁∇χ₁ on S₁ ⊂ 𝒪, booked in Y_e's local part. Therefore

  **z_{c→e} = θλ_𝒪·a_k**,  a_k := ‖[L,χ₁]^ψC + p₁∇χ₁‖_{L²(r≤ρ_b)→L²(S₁)},

  a_k ≤ Schur(c_u|E| + c_g|∇E|) + sup(rc_ψ)P_ℓ·Schur(|E|) + (1.5/ℓ)P_ℓ·min(1, Schur|∇²Φ|, ρ_b/ρ_c′).

**Ext→core.** E_{e→c}y = [L,χ₂]^ψu₂ + p₂∇χ₂ + R_w, with u₂ = X(f + h) and f = χ̃₂y (Lemma 112-W). The data classes are:
- b_loc: L²([ρ_a, ρ_c]), Schur test;
- b_S1: L²(S₁), which is all that Y's output feeds;
- b_flux: sup W²|G| on r ≥ ρ_a, pointwise kernel majorants with |∇E|, |∇²E| (finite differences) and |∇³Φ|;
- b_om: sup W|m| on r ≥ ρ_a, k ≠ 0, with |E|, |∇E|, |∇²Φ|;
- cw_·: the same four for the remnant R_w on [ρ₀, ρ_b]. Ungapped flux near-field uses the CZ symbol bound ‖∇u‖ ≤ ν⁻¹‖G‖_{L²} (|ξ|²/|λ + iξ₁ + ν|ξ|²| ≤ 1/ν).

Then

  **z_{e→c} ≤ θ⁻¹(1 + t)·max(b_flux + cw_flux, b_om + cw_om, (b_loc + cw_loc)/λ_𝒪)**  (the h part uses the same classes).

### 4.1 Lemma 112-L (loop, and the odd-order parametrix) [PROVED]
**Statement.** Write E = [[0, X], [Y, 0]] on Y_c ⊕ Y_e. This sets aside Z₁, the rank-one E_Ω (corrected into C's border, 105) and R_w's exterior-diagonal part (flagged in R6). Let A_m := A·Σ_{j<m}(−E)^j. Then:
- DF(x̄)A_m = I − (−E)^m.
- E^{2n+1} = [[0, (XY)^nX], [(YX)^nY, 0]], so its θ-optimised Perron norm is ≤ Π_c^n·√(‖X‖‖Y‖), with Π_c := ‖XY‖_{Y_c→Y_c}.
- ‖A_m‖ ≤ ‖A‖Σ_{j<m}‖E‖^j.

*Proof.*
1. The first identity is telescoping.
2. For the block powers: E² = diag(XY, YX), and ‖(YX)^nY‖ = ‖Y(XY)^n‖ ≤ ‖Y‖Π_cⁿ.
3. For the Perron norm: the off-diagonal Perron norm of [[0, P], [Q, 0]] is √(‖P‖‖Q‖). ∎

**What this means.**
- The **plain condition** of 105 §5.2 is √(‖X‖‖Y‖) < 1, i.e. z_{c→e}z_{e→c} < 1.
- The **real condition** is Π_c < 1, with the order m chosen so that Π_c^{(m−1)/2}√(‖X‖‖Y‖) < 1 − Z₁.
- The price is Z₂ × (Σ‖E‖^j)².

**Loop formula.** Π_c does **not** depend on Y_e except through h:

  **Π_c(w) ≤ a_k·[ (b_S1 + cw_S1) + t·max(λ(b_flux + cw_flux), λ(b_om + cw_om), b_loc + cw_loc) ]**,

and the max equals b_loc + cw_loc for λ_𝒪 ≤ λ* := (b_loc + cw_loc)/max(…) (≈ 0.1–0.4 for k ≥ 1). **w must be measured at the same λ_𝒪.** A small λ_𝒪 makes the loc→flux part of w cost 1/λ_𝒪, so this is a trade-off that 110/111 must resolve.

## 5. Numbers (rc_ring.log, rc_loop.log; IND)

Best layout per k (equal layout, R₁ = 20, R₂ = 10⁴, ℓ = 1.24):

| k | a (z_{c→e}/θλ) | b_S1+cw_S1 | b_loc+cw_loc | λ* | **Π_c(w=0)** | plain Perron a·(b_loc+cw_loc) | **w\* (Π_c<1)** | E³ Perron |
|---|---|---|---|---|---|---|---|---|
| 0 | 8.5 (best 6.2 wide) | 1.5e3 | 1.7e3 | 246 | **1.3e4** (best 5.7e3) | 1.4e4 | — | ≫1 |
| 1 | 0.74 | 0.21 | 65 | 0.32 | **0.15** | 48 | **0.017** | 1.06 |
| 2 | 0.74 | 0.16 | 15 | 0.13 | **0.12** | 11 | **0.074** | 0.38 |
| 4 | 0.74 | 0.13 | 7.0 | 0.11 | **0.096** | 5.2 | **0.149** | 0.22 |
| 8 | 0.74 | 0.12 | 4.3 | 0.11 | **0.087** | 3.1 | **0.226** | 0.15 |
| 16 | 0.74 | 0.11 | 2.9 | 0.12 | **0.082** | 2.1 | **0.300** | 0.12 |

Π_c(w=0) over the requested grid (best of both layouts):

| k \ (R₁,R₂) | (20,100) | (20,200) | (20,10³) | (30,10³) | (50,10³) | (20,10⁴) | (30,10⁴) | (50,10⁴) |
|---|---|---|---|---|---|---|---|---|
| 0 | 1.2e4 | 7.2e3 | 8.6e3 | 7.4e3 | 6.3e3 | 1.0e4 | 9.0e3 | 5.7e3 |
| 1 | 1.1e4 | 7.7e3 | 671 | 668 | 707 | 0.15 | 0.16 | 0.21 |
| 2 | 3.8e3 | 768 | 1.03 | 1.27 | 2.6 | 0.12 | 0.13 | 0.18 |
| 4 | 82 | 5.0 | 0.75 | 1.02 | 2.2 | 0.096 | 0.12 | 0.17 |
| 8 | 11 | 3.8 | 0.68 | 0.96 | 2.1 | 0.087 | 0.11 | 0.16 |
| 16 | 11 | 3.6 | 0.65 | 0.93 | 2.1 | 0.082 | 0.10 | 0.16 |

(R₂ = 100 and 200 fail at every R₁ ∈ {20, 30, 50}; the full 24-configuration table per k is in rc_loop.log.)

**Readings.**
- **Small R₁ and a very wide overlap win.** Everything is controlled by (a) 1/ℓ in the cut derivatives and (b) the multipole gap ratios e^{−ℓ_gap}. Both need ln(R₂/R₁) ≳ 5.3. The wide layout helps only at small R₂.
- **The high-k floor.** a → 0.72–0.93, not e^{−κg}. At k = 16 (R₁ = 20, R₂ = 10⁴) it splits as ψ-term 0.44 + pressure 0.35 + local 2e-5.
  - The ψ-term is λψ∇^⊥χ, with ‖u‖_{L²(S₁)} ~ 1/(kΩ) coming from the potential (Leray) part. So |k|Ω̄·‖u‖ is k-independent.
  - Physically, the pressure acts instantaneously at every k.
  - **105 §6.2 ("glue essentially free for |k| ≳ 5–10") is wrong for these terms.** Only the local transport/viscous part (2e-5) is exponentially small.
- **b_om (Ω-class, 3.7–14) and cw_loc (1.8–29)** dominate z_{e→c}. They enter Π_c only through t, which is why w* is small at k = 1.

## 6. k = 0: the L² loop is intrinsically large

This needs no sharp numerics:
- Oseen at k = 0 carries a unit L² datum along the wake. The wake of G₀ at distance d has amplitude ≈ (2√(πνd))⁻¹ and width ≈ √(4νd), so it integrates to ≈ 1 per unit upstream length.
- Therefore ‖u₁‖_{L²(S₁)} for L² data on r ≤ ρ_b grows ∝ ρ. That is 875 at R₂ = 10³ and 7.2e3 at 10⁴ (Schur, R₁ = 20).
- The ψ-term then carries it into a, and the reverse map b_S1 (S₁ front → S₂ front is downstream) is O(ρ) as well.
- So Π_c(k=0) grows with the overlap in any L²-based Y_c. This is the same obstruction as 106 §1 (k = 0 Oseen unbounded on L²), now for the core data norm on a large D₂.

**REQUIREMENT K0.** At k = 0, Y_c on D₂ must be the 12-type weighted norm (flux ⊕ FORCE column), and C must be certified in it. In that norm the transport commutators are 0.05–0.10 (106 §1, px_logcut, flux booking, wide log cut), but 106 omitted the ψ and pressure terms. Recomputing Π_c(k=0) with Lemmas 112-C/Ψ/P in the weighted norm is **OPEN** (script-sized: rc_ring's pointwise route with W-weights on both sides).

## 7. Status table

| item | status | evidence |
|---|---|---|
| Wake-corrected reference L_w (χ_w on in [ρ_a,ρ_b]); E_ee wake → (1−w)⁻¹; data gap kept | **CLOSED (PROVED)** | Lemma 112-W |
| Explicit E_{e→c}, E_{c→e} with pressure | **CLOSED (PROVED)** | Lemma 112-W, 105-E |
| Pointwise commutator; only ∇u needed (105 §4 corrected; REG-𝒪 → H¹) | **CLOSED (PROVED)** | Lemma 112-C |
| ψ gauge and conformal Poincaré P_ℓ = max(1, ℓ/π) | **CLOSED (PROVED)**; gauge change REQUIRED in 105 §1 | Lemma 112-Ψ |
| Pressure cost (1.5/ℓ)P_ℓ × gap ratio (≈ 0.35–0.5) | **CLOSED (PROVED)** exterior and proxy; true-C multipoles OPEN | Lemma 112-P |
| Y_c input extension constant K_Y | **REDUCED** (form PROVED; value crude 4.4–5.2; not in tables) | Lemma 112-Y |
| z_{c→e} = θλ_𝒪 a_k, z_{e→c} formula (all Y_e classes) | **CLOSED (formula)**; values IND | §4 |
| Plain 2×2 Perron z_{c→e}z_{e→c} < 1 | **FAILS** (≥ 1.7 at every k ≤ 16, every layout; IND) | rc_loop.log |
| Odd-order parametrix; condition Π_c < 1 | **CLOSED (PROVED)** | Lemma 112-L |
| Π_c < 1, k = 1..16 | **REDUCED (IND)**: 0.08–0.15 at (20, 10⁴), w = 0; needs w < w*_k (0.017 … 0.30), true C, K_Y | §5 |
| Π_c, k = 0 | **OPEN, FAILS in L²** (intrinsic); needs REQUIREMENT K0 | §6 |
| High-k gluing exponentially small (105 §6.2) | **RETRACTED** for pressure/potential terms; floor a ≈ 0.72–0.93 | §5 |
| R₂ ≈ 10⁴ needed (R₂/R₁ ≥ 200; core cut out to r ≈ 10⁴) | **COST FLAG** (conflicts with 105 §6.4's small-core lever) | §5 |

## 8. Self-referee

- **R1 (Schur on anisotropic kernels).** Sup-row × sup-column loses the wake direction, so every a, b is an upper bound. The loop is made small by the gaps and ℓ, not by directionality (105 §5.3). A sector split would help the O(1) terms, but the ψ and pressure parts are ring-global (they use Lemma 112-Ψ on the whole ring), so they do not sectorise. Not attempted.
- **R2 (proxies).**
  - The k ≠ 0 kernel is 106's damped-Leray proxy (L² calibration ≤ 3% at k ≤ 4).
  - C is whole-plane Oseen: no wall and no Ū in the core. That is legitimate only because S₁ is at r ≥ 20·e^{0.8L}.
  - The wake plug-ins are 106's: C_D = 1.36, lift 0.2 (these enter |Ū|, |∇Ū| and cw).
  - FD ∇²E uses a step ≤ 1e-2, only on gapped points.
- **R3 (K_Y omitted from the tables).** Applying 4.4 (equal layout) gives Π_c ≈ 0.36–0.67 for k ≥ 1 at (20, 10⁴). k = 1 then needs w ≲ 0.005. The shift of the effective data radius by e^{ℓ′} was also not recomputed.
- **R4 (the ψ-term is the floor).** sup(rc_ψ) uses the sup of |k|Ω̄|χ′| over the ring. The potential part of u outside the data support is a harmonic gradient, so a multipole argument like Lemma 112-P(ii)/(iii) would give another factor e^{−ℓ_gap}. That is not proved here; it is the obvious next lever on the floor.
- **R5 (λ_𝒪 trade-off).** Π_c uses λ ≤ λ*, i.e. 0.1–0.3 at k ≥ 1. w (110/111) must be quoted at that λ_𝒪. If w(λ*) is large because the loc→flux booking of B_wX costs 1/λ, the parametrisation must be redone with the actual w(λ).
- **R6 (things ignored).**
  - The exterior-diagonal part of R_w on [ρ_a, ρ_b]: its local L² norm is ≤ cw_loc·(χ̃₂ share); it becomes a d_e entry in the E^m Perron.
  - Z₁, E_Ω.
  - Harmonic coupling through ū_j, j ≠ 0: only a lift amplitude was added to |Ū|, as 106 did. The per-k analysis is not a time-convolution bound.
- **R7 (numbers I did not recheck).** 106's calibration and the wake/lift plug-ins; 105's radius ordering; 83's identical-weight claim (r_c = 1).
- **R8 (reproducibility).** `python3 rc_ring.py` (≈ 3.5 min, all 6 k × 24 configurations), then `python3 rc_loop.py`. `--quick` gives k = 0, 1, 4 on a coarser grid (1 min); it agrees to ≤ 5% with the full run on shared entries.

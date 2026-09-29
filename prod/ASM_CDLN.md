# ASM_CDLN — asm-cd-lnR: sharpening Lemma C's C_D (asm_cdln_, round 1, awaiting referee)
Notation (ASM_K0CYL, ASM_N57): L = ∂₁ − νΔ, ν = 1/25, a = 1/(2ν) = 12.5, r = |x|, σ = d(x) = |x| − x₁, W² = (1+r)(1+σ),
E = {|x| > R}, Γ = {|x| = R}, Lh = 0 in E, h → 0 at ∞, M := sup_Γ W|h|. Pure math. Check script asm_cdln_check.py (<5 s, sympy).

## 1. New exact supersolution [PROVED]
(r,σ) calculus: |∇r| = 1, ∇r·∇σ = σ/r, |∇σ|² = 2σ/r, Δr = Δσ = 1/r, ∂₁r = 1 − σ/r, ∂₁σ = −σ/r. The script checks these against Cartesian derivatives at 4 points (agreement 1e-16).
For g(σ): Lg = −(1/r)[2νσg'' + (ν+σ)g']. With g = (1+σ)^{-1/2}:
  L(1+σ)^{-1/2} = (1/r)(1+σ)^{-5/2}[ν/2 + (1/2 − ν)σ + σ²/2] > 0   (ν < 1/2; the script checks the identity exactly, residual 0).
More generally, (1+σ)^{-β} is a supersolution whenever ν(2β+1) ≤ 1.

## 2. Consequence: Lemma C' [PROVED]
ψ₁ := (1+R)^{-1/2}(1+σ)^{-1/2} is smooth on Ē and positive. It satisfies Lψ₁ ≥ 0, and on Γ, ψ₁ = 1/W exactly. By the same comparison argument as K0CYL §3(iii) (weak maximum principle on E∩B_ρ, h → 0, ψ₁ ≥ 0):
  |h(x)| ≤ M·(1+R)^{-1/2}(1+σ(x))^{-1/2}   for all x ∈ E.
Hence:
  (a) sup_{R≤|x|≤ρ} W|h| ≤ √((1+ρ)/(1+R))·M. **C_D = 1 on Γ itself, and ≤ √K on the annulus |x| ≤ K(1+R)**, independent of R.
  (b) In the weight W_R := √((1+R)(1+σ)), which is ≤ W on E, **sup_E W_R|h| ≤ sup_Γ W|h|, with constant exactly 1** (sharp).
  (c) The result is pointwise and sharp on Γ, and it also bounds the upstream region: there |h| ≤ M/((1+R)√2)·(1+o(1)).
Under Ŵ (Ŵ² = (1+r)(1+tanh σ)) this does NOT carry over: 1/Ŵ on the upstream Γ is ≈ (2(1+R))^{-1/2}, not O(1/R). Not redone.

## 3. What (a) does not give, and why C_D on all of E cannot be O(1) [ESTIMATED]
Wψ₁ = √((1+r)/(1+R)) is unbounded as r → ∞. So Lemma C' does not replace Lemma C on all of E in the W norm.
Lower-bound heuristic, which makes the item's target ln R the right order:
- Take data h = 1/W on the downstream half of Γ. Near the axis, W^{-1} ≈ (1+R)^{-1/2}(1+y²/2R)^{-1/2}, so the mass ∫h dy ≈ √2·ln(R)-order.
- The k=0 flux ∫h dx₂ is conserved downstream. At x₁ ≈ aR² the Gaussian smoothing width √(νx₁) covers |y| ≤ R, which gives W|h| ≈ (4πν)^{-1/2}·c·ln(aR).
- So the true C_D is ~ c·ln R, not O(1).
This is not proved: it needs a lower bound on the Oseen smoothing, which is routine but not written.

## 4. Two negative facts about barrier design
(N1) [PROVED by exact symbolic computation for the tested family; the general statement is ARGUED]
- Product barriers ψ = r^{-1/2}(1+kσ)^{-β} with νkβ = 1/2 (the steepest admissible core) are NOT supersolutions. L(ψ)/ψ·r²(1+kσ)² has the leading term −(75/2)rσ at β = 1/2, and it is negative for β = 1/4, 1/8, 1/12 as well (script output).
- Reason: at leading order, ψ = r^{-γ}h(σ) needs 2νσh'' + (ν+σ)h' + γh ≤ 0. This is Kummer's equation. For γ = 1/2 the only even, smooth, positive solution is e^{-aσ} (the Oseenlet). The σ^{-1/2} tail, which is what 1/W needs, exists only for γ < 1/2, and then Wψ ~ (rσ)^{1/2−γ} is unbounded.
- So no single-scale product barrier gives a finite C_D. The ln R must come from a source construction truncated at scale ~aR².
(N2) [ESTIMATED by scaling; the constants are not computed]
- The Lemma C barrier itself (single layer at r = R−δ with μ = 1/(c₀W)) has sup_E Wψ ≳ R^{1/3}. Its lower bound on Γ is fine. The upper bound fails: flank sources behind the top point x = (0,R) accumulate along the circle up to arc angle ε ~ (8/(aR))^{1/3}, so ψ(top) ~ μ·R^{1/3} while W(top) ≈ R.
- Downstream along the "flank sheet" x = (X, ≈R), Wψ ~ R^{1/2}X^{-1/4}.
- Hence NO sharper estimate of the existing barrier can reach ln R. The barrier itself must change. The √R in Lemma C is not merely a loose estimate.

## 5. Barrier design that should give O(ln R) [SKETCH, NOT PROVED]
ψ = ψ_D + ψ_U, splitting Γ at x₁ = 0 (upstream half: W ≥ 1+R, so the target there is 1/(1+R)).
- ψ_D = ∫_{|q|<R} Φ(x − (0,q)) m(q) dq, with sources on the vertical diameter, inside the disk. Take m(q) = A(1+R)^{-1/2}(1+q²/2R)^{-1/2}.
  - Heat-kernel mass preservation (2νa = 1) gives ψ_D ≈ m(x₂) on the downstream half of Γ.
  - Far downstream on the axis, Wψ_D ≈ A(4πν)^{-1/2}·√2·ln(aR)-order.
  - Upstream, e^{-ad} kills it.
- ψ_U = a layer on the upstream half-circle with **wake-weighted, flank-reduced density** μ(α) ≈ c₀^{-1}(1+R)^{-1}·√(1−cos α) + O(R^{-4/3}), where α is the angle between the tangent and e₁. This removes the flank-sheet R^{1/3} of (N2): at the flank the accumulation ~R^{1/3} supplies the lower bound, and along the sheet Wψ_U ~ R^{1/6}X^{-1/4} ≤ R^{-1/12}.
- Expected result: C_D ≤ C₁ + C₂·ln(aR), with C₂ ≈ (4πν)^{-1/2}·√2·A ≈ 2–5, i.e. C_D(200) ≈ 20–50. That would give e₀ ≈ 1234·(1+C_D) ≈ 3e4–6e4 against 4.95e6 now, a factor ≈ 100 [ESTIMATED; better than the factor 10 the item hoped for].
- Remaining proof obligations:
  - (i) A lower bound for Φ at small |z| (flank tips): monotonicity of √s·e^sK₀(s).
  - (ii) The Gaussian-sum upper bounds for ψ_D in all regions of E: split |x₂−q| ≤ x₁ and |x₂−q| > x₁, then the upstream region.
  - (iii) The lower and upper bounds for ψ_U with the accumulation integral along the circle.
  All are elementary 1-D integrals. None needs a computation beyond evaluating closed forms.

## 6. Status
| piece | status |
|---|---|
| L(1+σ)^{-1/2} ≥ 0 exact identity | PROVED (symbolic, residual 0) |
| Lemma C': \|h\| ≤ M(1+R)^{-1/2}(1+σ)^{-1/2} in E; C_D=1 in weight W_R; ≤ √K on \|x\| ≤ K(1+R) | PROVED |
| C_D on all of E in weight W: O(ln R) | NOT PROVED (sketch §5) |
| true C_D ≳ ln R | ESTIMATED (§3) |
| product barriers fail (N1) | PROVED for tested family; ARGUED in general |
| existing layer barrier ≳ R^{1/3} (N2) | ESTIMATED (scaling) |
| Ŵ variant | NOT covered by Lemma C' |
Possible assembly shortcut: if the k=0 exterior output norm can be taken as sup_E W_R|ω| instead of sup_E W|ω|, Lemma C' gives C_D = 1 and e₀ ≤ 2·C_ΦC_tot ≈ 2.47e3, a factor 2000. This needs a check of every downstream use of e (Lip monomials, RBWA) with W replaced by W_R ≤ W, which weakens far-field control. NOT checked.
No MORNING_RUNS entry: nothing here needs a run.

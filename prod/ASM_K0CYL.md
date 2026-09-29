# ASM_K0CYL — cylinder/exterior correction for the k=0 kernel bounds (asm_k0cyl_, round 1, awaiting referee)
Pure math. The only computation was a <1 s floating evaluation of the closed-form constants c₀ and C_D in §3 (an inline python one-liner, not saved). No MORNING_RUNS entry.
Notation as in ASM_N57/K0N/K0O/K0F (code units): ν = 0.04, a = 1/(2ν) = 12.5, L = ∂₁ − νΔ, Φ = (2πν)⁻¹e^{a z₁}K₀(a|z|), d(z) = |z| − z₁, W² = (1+|x|)(1+d(x)), T = whole-plane inverse (ω = −∇Φ*g), E = {r > R}, Γ = {r = R}, G = sup_E W²|g|.
Accepted inputs used: C_ΦC_tot(R) = 1234.4 at R = 200 (ASM_K0F; data on E, output on E); |Φ(z)| ≤ (4πν)^{-1/2}|z|^{-1/2}e^{−a d(z)} (ASM_THM_EBLOCK, accepted); T1 (1+d(x) ≤ (1+d(y))(1+d(z))) and W submultiplicative (exk_EXTERIOR §1); √(1+s)e^{−as} ≤ 1; e^tK₀(t) decreasing; exk §6 (no-slip Biot–Savart zero extension is exact).

## 0. Answer in one paragraph
Option (b) holds in a precise form, but it does not make the correction vanish. It moves the correction from the cylinder |x| = 1 to the circle r = R, where it can be bounded.
In the D3/DtN architecture (interior r < R certified by FD with the exact k=0 DtN row, exterior E wall-free), the cylinder lies inside the certified interior block. No whole-plane k=0 bound is ever applied to a domain containing the wall. So there is **no |x| = 1 correction in the NK chain**. The price is an **r = R layer correction**: on E, the true exterior k=0 field equals T(1_E g) plus an L-harmonic function h in E that carries the ω-trace on Γ.
Lemma C below bounds h by a maximum principle with an explicit barrier, in exactly the pairing the accepted kernel bounds use: Dirichlet trace sup_Γ W|·| (the Y4/ω-DtN row weight of ASM_YNORM_K0DTN) → sup_E W|·|. The same lemma also holds with Ŵ in place of W.
Option (a) at |x| = 1 is not viable for ω. The no-slip wall prescribes velocity, not an ω-trace, so the maximum principle is unavailable there. The Φ_n-basis is conditioned like e^{25} (exk §5). This is why the DtN truncation is the right mechanism.

## 1. Representation on E [PROVED]
Let ω solve Lω = ∇·g in E, with ω|_Γ = φ and ω → 0 at ∞. Here g is the k=0 exterior data in flux form, with (ū−e₁)ω and uω̄₀ moved to data as in ASM_BOUT's flux lemma. Set h := ω − T(1_E g). Then Lh = 0 in E, h|_Γ = φ − (T1_E g)|_Γ, and h → 0 at ∞, because both terms decay: W|ω| < ∞ by the X-norm and W|T1_Eg| < ∞ by ASM_K0F. Hence
  sup_E W|ω| ≤ C_ΦC_tot·G + C_D·( sup_Γ W|φ| + C_ΦC_tot·G ).     (R)
There is no single or double layer and no Neumann trace. This is why the τ_N obstruction of ASM_ETACOUP_TR (B1)–(B4) does not arise at k=0.

## 2. Why not |x| = 1 [PROVED as a statement about the architecture]
- In D3 (exk §5), the body and its boundary layer lie in r < R and are carried by the certified FD interior inverse together with the exact DtN rows.
- The accepted k=0 kernel results K0N/K0O/K0F are used only with data on E and output on E. The K0O region-I bound also allows data in r < R, but in the DtN architecture those data are interior unknowns, not T-convolved.
- The only place a whole-plane k=0 bound touched the cylinder is E_m of ASM_THM_EBLOCK (mass source in |y| ≤ ρ₀). In the DtN architecture that source is an interior (FD) object, and its exterior effect enters only through the Γ-trace φ. So it falls under (R), and the "cylinder correction for E_m" caveat is **replaced by C_D**.
- The alternative full-domain architecture (ASM_BOUT parametrix, B_out on r > 1) does need a cylinder term. That term is ε_cyl ≤ 0.358G (accepted in ASM_BOUT) together with the no-slip boundary inverse B_in′. It is unaffected by this item and stays MISSING there.
- Velocity level: by exk §6 the zero extension across the no-slip wall is exact, so the Biot–Savart velocity has no cylinder layer either. The k=0 W|∇ψ₀| output is FALSE for sup-W² data anyway (ASM_N57V), so nothing is lost here.

## 3. Lemma C (weighted exterior Dirichlet bound, k=0) [PROVED; constants floating, trivially interval-certifiable]
Let Lh = 0 in E, h continuous on Ē, h → 0 at ∞. Then
  sup_E W|h| ≤ C_D(R)·sup_Γ W|h|,  with C_D(R) := (4πν)^{-1/2}·[ 4π√r + 2πr/√(1+r) ]/c₀,  r = R − δ,
  c₀ := 2δ(2πν)⁻¹e^{−2aδ}K₀(2aδ)/√((1+2δ)(1+4δ)).
The same holds verbatim with Ŵ (h-capped) in place of W.
With δ = 0.012: c₀ = 0.0937, and C_D = 2.00e3 (R = 50), 2.83e3 (R = 100), **4.01e3 (R = 200)**.

**Proof.**
(i) Barrier. Let ψ(x) := ∫_{|y|=r} Φ(x−y)μ(y)dS_y with μ = 1/(c₀W(y)). The sources lie inside the disk, so Lψ = 0 and ψ > 0 in E, and ψ → 0 at ∞.
(ii) Lower bound on Γ. Fix x ∈ Γ and let ŷ = r x̂. On the arc of length 2δ around ŷ we have δ ≤ |z| ≤ 2δ, with z = x − y.
- Since d ≤ 2|z|, Φ(z) = (2πν)⁻¹e^{−ad(z)}e^{a|z|}K₀(a|z|) ≥ (2πν)⁻¹e^{−4aδ}·e^{2aδ}K₀(2aδ).
- W(z) ≤ √((1+2δ)(1+4δ)).
- By submultiplicativity, 1/W(y) ≥ 1/(W(x)W(z)).
Hence ψ(x) ≥ 1/W(x) on Γ. This step holds at every angle, including the upstream point, which is the worst case for d.
(iii) Comparison. Set M = sup_Γ W|h|. Then ±h ≤ Mψ on Γ, and both sides → 0 at ∞. The weak maximum principle for L on E ∩ B_ρ, with ρ → ∞, gives |h| ≤ Mψ on E. L has no zeroth-order term.
(iv) Upper bound. Use T1, the inequality √(1+|x|) ≤ √(1+|y|) + √|z|, and Φ√(1+d(z)) ≤ (4πν)^{-1/2}|z|^{-1/2}. Then
  W(x)Φ(z)/W(y) ≤ (4πν)^{-1/2}[ |z|^{-1/2} + (1+r)^{-1/2} ].
The factor (1+d(y))^{1/2} cancels exactly.
For |x| ≥ R > r = |y|: |z| ≥ ½|Rx̂ − y| ≥ ½·2r sin(|φ|/2) ≥ r|φ|/π. So ∫|z|^{-1/2}dS ≤ √(π/r)·r·4√π = 4π√r, and ∫(1+r)^{-1/2}dS = 2πr/√(1+r). Therefore Wψ ≤ C_D. ∎
(v) Under Ŵ: T1 and submultiplicativity hold for Ŵ (ASM_K0CAP), Ŵ ≤ W in step (ii), and d̂ ≤ d in step (iv). The same constant results.

Sharpness [ESTIMATED]: the √R growth comes from charging every source (1+r)^{-1/2}. For boundary data 1/W on the downstream half of Γ, the advected wake mass is ~ln R, which suggests the true C_D ~ (4πν)^{-1/2}·O(ln R)/c₀, i.e. ~10²–10³. C_D ≥ c·ln R [heuristic lower bound].

Scope: Lemma C is for the e₁-Oseen operator, with the mean-flow perturbation in flux data as in (R). With ū₀·∇ kept in the operator (L♯₀ of ASM_OSEENDTN), the nonlocal term v[ω]·∇ω̄₀ destroys the maximum principle. That variant is NOT covered.

## 4. Assembled exterior k=0 constant (P_ee block, homogeneous trace) [PROVED given the accepted inputs]
P_ee imposes ω = 0 on Γ (ASM_OSEENDTN §1). So φ = 0 in (R), and
  e₀ := ‖(E₀₀)⁻¹‖_{(sup W²|g|) → (sup_E W|ω|)} ≤ C_ΦC_tot(1 + C_D) = 1234.4·(1 + 4.01e3) ≈ **4.95e6 at R = 200** (floating).
- With the trace row nonzero (the DtN/Schur interface), the extra term C_D·sup_Γ W|φ| appears, with weight W on Γ. This matches the Y4 = Ŵ-trace weight that ASM_YNORM_K0DTN adopted.
- Pairing assumed: data in sup W²|g| (flux, Y₀); output in sup W|ω| (the R-b e-component); trace in sup_Γ W|·|. The W²|∇ω| and W|∇ψ| outputs are not provided. They are BLOCKED and FALSE respectively (ASM_N57 §3, ASM_N57V).

## 5. asm-oseendtn E2: k=0 block inside P_ee and its coupling to k ≠ 0 [PROVED structure; verdict INDICATIVE]
Write P_ee = [[E₀₀, E₀ₙ],[Eₙ₀, Eₙₙ]], with 0 = the k=0 exterior block and n = the k ≠ 0 blocks. Referee E2 is correct: Lemma 2♯ gives c♯₀ = 0, so E₀₀⁻¹ must come from §4 (steady Oseen plus Lemma C), not from Lemma 2♯. Block Schur gives
  ‖P_ee⁻¹‖ ≤ max-row form with θ₀ₙ := e₀‖E₀ₙ‖·eₙ‖Eₙ₀‖ < 1 required, where eₙ = ‖Eₙₙ⁻¹‖.
- E₀ₙ (k = ±1 → 0, flux form, ASM_K0N §5, PROVED): W²|g| ≤ 2a₁(R)‖h‖_{X₁}/(1+R). So e₀‖E₀ₙ‖ ≤ 2C_ΦC_tot(1+C_D)·2a₁/(1+R) = 24.57(1+C_D)a₁ ≈ **9.9e4·a₁(200)**.
  - asm-r1-patch: that line holds only with the §8.4 uncapped k ≠ 0 weights. Under R-b k ≠ 0 weights (Ŵ³V, Ŵ²V; ASM_THEOREM §10.2-R1) the gain is (1+R)^{−3/4}·2√2 instead of 2/(1+R), so e₀‖E₀ₙ‖ ≤ 4√2 C_ΦC_tot(1+C_D)(1+R)^{−3/4}a₁ = 130.8(1+C_D)a₁ ≈ **5.25e5·a₁ (R = 200, C_D = 4.01e3)**, 366.9(1+C_D)a₁ ≈ **7.34e5·a₁ (R = 50, C_D = 2.00e3)**. θ₀ₙ ≫ 1 either way; the verdict is unchanged and worse by 5.3×.
- Eₙ₀ (0 → ±1): g = v̄₁ω₀ + v₀ω̄₁. With ω₀ ∈ W (X₀) and Y₁ = W², we get W²|v̄₁ω₀| ≤ W|v̄₁|·W|ω₀| ≤ a₁‖ω₀‖, with **no (1+R)⁻¹ gain**. The v₀ω̄₁ term needs W|v₀|, which is unavailable (ASM_N57V, FALSE). So ‖Eₙ₀‖ is **not finite in the adopted norms** unless v₀ is taken from the interior/DtN solve or the X₁ weight is weakened.
- eₙ ≥ 1/c♯₁ ≈ 176 (L²), and in sup norms M₁ ~ 10⁷ (exk §2).
Verdict: θ₀ₙ ≫ 1 even ignoring the v₀ term: 9.9e4·a₁ × 176·a₁ with a₁ ≈ 0.9 [INDICATIVE]. So **an η_coup-type term re-enters through the 0 ↔ ±1 off-diagonals of P_ee**, exactly as the referee predicted. This happens even with C_D replaced by its heuristic 10². A Neumann/Schur on P_ee over k = 0 cannot close.
Consequence: the exterior k ∈ {0, ±1} coupling must be resolved jointly and not perturbatively. There are two ways to do this.
- (i) Keep the exterior 0/±1 interaction in the certified finite block. This means enlarging R or adding exterior rows.
- (ii) Use the ASM_K0N recommendation "DE into A (DtN rows)" for k=0 and accept that the k=0 exterior inverse is only used with φ, g built from the certified solve.
Either way, Lemma C is the needed ingredient for the k=0 part.

## 6. Status
| piece | status |
|---|---|
| no |x|=1 correction in D3/DtN chain; correction moves to r=R | PROVED (architecture) |
| representation (R), no Neumann trace needed at k=0 | PROVED |
| Lemma C: sup_E W\|h\| ≤ C_D sup_Γ W\|h\|, C_D(200) ≤ 4.01e3, also for Ŵ | PROVED (numbers floating) |
| E_m (THM_EBLOCK) cylinder caveat | REPLACED by C_D via (R) in DtN architecture |
| e₀ (P_ee k=0 block) ≤ 1234.4(1+C_D) ≈ 4.95e6 | PROVED given accepted C_ΦC_tot |
| C_D sharp ~ ln R | ESTIMATED |
| L♯₀ variant (ū₀ in operator) | NOT covered (max principle fails) |
| full-domain B_out cylinder term (ε_cyl, B_in′) | unchanged, MISSING (ASM_BOUT) |
| E2 off-diagonals: E₀ₙ ≤ 2a₁/(1+R) gain; Eₙ₀ has no gain, v₀-term infinite; θ₀ₙ ≫ 1 | PROVED structure / verdict INDICATIVE |
No MORNING_RUNS entry: an interval evaluation of c₀ (K₀ at one point) is trivial but closes no gap, because the verdict in §5 is structural.

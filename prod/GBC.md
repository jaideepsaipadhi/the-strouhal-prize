# GBC — MID_LEMMA1 T4: does the truncated operator use γ_k? (item gammak-bc-check)

I answered this by reading the code only: omann.py, orbit.py, ladjac.py and corb.py. Nothing was run and no .py file was modified.

## 1. Verdict on T4

**T4's premise is FALSE for the Route B code path. The ω far-field row uses the k-dependent symbol.**
- DTN_HARMONIC.md was about `oseen_rows.build` / `omdtn.py` (`Lam`, `Q` built from ν only). Route B does not use that path.
- corb.py → `orbit.resid` / `ladjac.analytic_J` → `omann.Ann`.

Evidence (verified by reading):
- orbit.py:60 and ladjac.py:105 set `a.lam_e = 1j*k*Om; a.symbol()` for each harmonic k before building rows. After the loop, orbit.py:83 and ladjac.py:148 reset it to 0.
- omann.py:18–19 computes `mu = sqrt(lam^2 + 2 lam lam_e)`, with λ = 1/(2ν).
  - Derivation: ω = e^{λx}φ in lam_e ω + ∂_xω = νΔω gives νΔφ = (lam_e + λ − νλ²)φ. Since νλ² = λ/2, this is Δφ = (λ² + 2λ lam_e)φ.
  - So μ_k² = λ² + 2λ·ikΩ exactly. In Fourier form this is γ_k² = ξ₁² + 2iλξ₁ + ikΩ/ν.
- The ω row at i = Nr−1 (omann.py:61–78, orbit.py:79–81) is built from z = μ_k R, t = λ/μ_k, q2(z,t), tsin, j2 and rs. So it is k-dependent. At t = 1 (k = 0) it reduces to the steady formula.
- The drag source `s_src` and the free-stream data enter only at k = 0 (orbit.py:73). That is correct.
- The interior `-1j*k*Om*O[k]` term (orbit.py:68) matches assemble's `-le` (omann, ladjac.py:7).

**Side correction to MID_LEMMA1 §5.3 / DTN_HARMONIC.md.**
- Those files write γ_k = √(ξ₁² + 2iλξ₁ + ikΩ). The ν-consistent form is √(ξ₁² + 2iλξ₁ + ikΩ/ν), since 1/ν = 2λ = 25 at Re = 50.
- omann's μ_k already uses the correct 2λ·ikΩ.
- Lemma 1's lower bound on the symbol should be restated with ikΩ/ν.

## 2. What is still a mismatch (precise statement)

The truncated operator is **not** the restriction of the exact exterior operator. The reason is not γ₀ versus γ_k. There are two different defects.

**(M1) ω row: an asymptotic local approximation of the exact DtN.**
- Exact exterior Oseen harmonic, for r > R with U = e₁: ω = e^{λ r cos θ} Σ_m c_m K_m(μ_k r) e^{imθ}.
- The exact ω-DtN is therefore
  ∂_r ω = Λ_k^ω ω := λ cos θ · ω + e^{λR cos θ} Σ_m μ_k (K_m'/K_m)(μ_k R) P_m[e^{−λR cos θ} ω].
- The code replaces μ_k K_m'/K_m with the expansion −μ_k − 1/(2R) − a₁ j2/(μ_k R²). This is the expansion quoted at omann.py:76–77 (D2 / mms_d2), taken through O(m²/z) and pushed through the conjugation.
- Defect: B_k^ω := Λ_k^ω − Λ_k^{ω,code} = O(m⁴/|z_k|³) per θ-mode. At the resolved modes m ≤ Nt/2 = 16, with |z_k| ≈ λR ≈ 1250 (R = 100, ν = 0.04), this is roughly 3e-5. **This number is an estimate, not verified.**
- The row scaling rs = 1/(1 − q2) changes no solution and does not affect the equivalence.

**(M2) ψ row: Lam = |m| is the Laplace (potential) DtN, which is k-independent.**
- This is correct in form, because Δψ = −ω has no time derivative, so no γ_k belongs there.
- It is exact only if ω ≡ 0 for r > R. The exact condition is
  ∂_rψ + (|m|/R)ψ = −(Newtonian-potential trace of ω|_{r>R}).
- Defect: B_k^ψ ω := R·∂_r N[1_{r>R} ω]|_{Γ_R} + |m|-part. This is linear in the exterior ω, which is itself determined by the boundary trace through (M1).
- For k ≥ 1 the exterior ω decays exponentially in r, with a rate set by Re μ_k − λ > 0. For k = 0 it is the steady wake, which decays only algebraically. The code ignores this at every k, including k = 0.

## 3. How Lemma 1's tail bound transfers (corrected T1–T4)

Let L_k^ex be the truncated harmonic-k tail operator with the exact pair (Λ_k^ω, Λ^ψ + B^ψ), where U_R = e₁ + ∇^⊥(χ_R ψ̄) as in T1.
- By T2–T3 (still PLAUSIBLE, and owned by item mid-dtn-transfer), (L_k^ex)^{-1} = restriction of the exterior inverse. Hence ‖(L_k^ex)^{-1}‖ ≤ C_L1(k), the Lemma 1 constant evaluated with a(U_R), G(U_R) and G_s(U_R).
- The code operator is L_k^code = L_k^ex − B_k with B_k = (B_k^ω, B_k^ψ), supported on the Γ_R rows only.
- By Neumann series: if β_k := C_L1(k)·‖B_k‖_{trace→dual} < 1, then
  ‖(L_k^code)^{-1}‖ ≤ C_L1(k)/(1 − β_k).
- So **Lemma 1 transfers to the code's truncated operator with the factor 1/(1 − β_k)**. This works provided B_k is bounded rigorously in the trace norm that Lemma 1's boundary term uses (H^{1/2}(Γ_R) → H^{−1/2}(Γ_R)).
- Alternatively, B_k can be charged to the Schur closure in the same slot as U − U_R.

**T4, restated.** The failure mode "steady γ₀ at every k" does not occur in omann/orbit/ladjac. The remaining obstruction is quantitative, namely a rigorous bound on ‖B_k‖. It is not structural.

## 4. What remains: pure mathematics, no computation needed

1. **Rigorous remainder for z K_m'(z)/K_m(z) + z + 1/2 + …** at complex z with arg z_k small (arg μ_k ≈ ½·atan(0.0612k)).
   - Use Olver's error bounds for the Hankel expansion, uniform for m ≤ Nt/2, applied to the conjugated operator.
   - Estimated result: ‖B_k^ω‖ ≲ C m_max⁴/|z|³.
   - Caveat: modes with m > Nt/2 are not represented. In the exact operator they are handled by the Lemma 1 tail space, not by B.
2. **Bound on B^ψ.** Bound the Newtonian potential of the exterior ω, using the exponential/wake decay of the exact exterior solution.
   - This is the only piece that is present at k = 0 and is not small in 1/R without wake estimates.
   - It needs D3_EXTERIOR's η(R).
3. Restate the Lemma 1 symbol bound with ikΩ/ν.

## 5. MORNING_RUNS

**No entry proposed.**
- I am not absolutely sure that any small computation closes items 1–2. Both are analytic bounds.
- No referee agreement exists.
- Per the user's direction, computation is proposed only when it is certain, with referee agreement, to close a gap.

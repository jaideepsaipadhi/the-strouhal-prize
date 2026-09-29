# FYN_YNORM: one explicit X/Y norm for the k = 0 truncated operator T_R (fyn_, Sept 25)

Method: mathematics only. The only computation was a few-second evaluation of closed-form expressions: max of q2 over θ, and the
sums of the D17 bound. **No MORNING_RUNS entry is proposed** (§7).
Setting as in FFP_EPSPSI §0: k = 0, Fix(S) (sine modes m = 1..M, M = Nt/2 = 24, Nyquist zeroed), ν = 0.04, λ = 1/(2ν) = 12.5,
z = λR = 2500 at R = 200, t = 1.

## 1. Key observation: the amplitude a_n is a WAKE-WEIGHTED Fourier coefficient of the ω trace
Multipole n at r = R: ω⁽ⁿ⁾(R,θ) = e^{z cosθ}K_n(z) sin nθ = A_n e^{−z(1−cosθ)} sin nθ, where A_n = e^{z}K_n(z).
Any exterior field in Fix(S), with the drag Oseenlet removed, therefore has the trace

  ω(R,θ) = e^{−z(1−cosθ)} φ̃(θ),   φ̃(θ) := Σ_{n≤M} a_n sin nθ,

and a_n is the amplitude in the unit of FFP_EPSPSI. A raw multipole has a_n = A_n, which gives Lemma P's normalization.
**So conventions (i)–(iv) only make sense when the X-norm controls the weighted trace φ̃ = e^{z(1−cosθ)}ω(R,·).**
A plain nodal sup of ω(R,·), or d3q13's algebraic weights, controls a_n only up to a factor e^{2z} = e^{5000}. That is why none of
the existing norms fits any of (i)–(iv) (FFP †1).

## 2. The norm (all weights explicit)
Nodes (i,j) with i = 0..Nr−1 and θ_j on the wake map. S_m(v) := discrete sine coefficient built from omann's analysis weights
(gp·dφ/2π, which are ≥ 0 and sum to 1), so v_j = Σ_m S_m(v) sin mθ_j and |S_m(v)| ≤ 2 max_j|v_j|.
Wake weight: w(r,θ) := e^{λ(r − x)} = e^{λ r(1−cosθ)}. At r = R it equals e^{z(1−cosθ)}.
Outer ω-row weight: W_j := e^{z(1−cosθ_j)}·(1 − q2_j) = e^{z(1−cosθ_j)}/rs_j. This undoes omann's row scaling rs.

**X** (unknowns ψ, ω, D):
  ‖x‖_X = max{ max_{i,j}|ψ_ij|/R²,  max_{i,j} w(r_i,θ_j)|ω_ij|,  max_{n≤M}|a_n(x)|,  c_D|D| },
  where a_n(x) := S_n( e^{z(1−cosθ_·)} ω_{Nr−1,·} ). The term max|a_n| is added explicitly, so κ_a = 1 (without it, κ_a = 2).
**Y** (rows):
  ‖y‖_Y = max{ interior ψ rows r²(Δψ+ω): max|y_ij|/R²;
               interior ω rows (incl. the Woods wall row): max w(r_i,θ_j)|y_ij|;
               outer ψ DtN row (r∂_r+Λ)ψ − R s_src D:  max_{m≤M}|S_m(y_ψ,out)|/R²;
               outer ω DtN row:  max_{m≤M}|S_m(W·y_ω,out)| }.
The 1/R² on every ψ row is exactly the "R²A_n" of Lemma P. The weight W on the ω row is exactly the "A_n" of E_m. Both defects are
therefore measured per unit of the same ‖a‖_∞. **This is convention (i)**: ℓ∞ amplitudes on the input, Fourier-mode sup on
the output rows.

Verified fact used here: at k = 0 (t = 1), q2(θ) = −z(1−c)²/2 + (c−1)/2 + (1 − 4c)/(8z) + c/(8z²) ≤ 0 for all θ. So
1 ≤ 1 − q2 = 1/rs and W_j ≥ e^{z(1−cosθ_j)} > 0. This was proved by hand and checked numerically: max q2 = −1.5e-4 at z = 2500 and
−1.6e-4 at z = 2320. W is therefore a legitimate positive row weight, and |rs| ≤ 1.

## 3. The defects in this norm (Δ depends on x only through a(x), and ‖a‖_∞ ≤ ‖x‖_X)
- **ω outer row.** On multipole n, the row defect with rs removed is res_n·A_n^{-1}a_n·ω⁽ⁿ⁾(R,θ) = res_n a_n e^{−z(1−c)} sin nθ.
  This uses D17: the residual is θ-independent, verified symbolically in MACHINERY §84. Multiplying by e^{z(1−c)} gives
  res_n a_n sin nθ, so **in the weighted trace the defect is a diagonal Fourier multiplier.** Then
  ‖Δ_ω x‖ = max_n|res_n a_n| ≤ ε_ω^{(i)} ‖a‖_∞ with ε_ω^{(i)} = max_{n≤M}|res_n| ≤ (M⁴/4 + 13M²/8 + M⁴/(4z²))/z³ = **5.37e-6**.
- **ψ outer row.** Lemma P with a_n in place of A_n gives, for each mode m, |S_m(ψ-defect)|/R² ≤ C_ψ z^{−3/2} Σ_n n|a_n|. Hence
  ε_ψ^{(i)} = C_ψ z^{−3/2} M(M+1)/2 = **7.42e-3**, with C_ψ = π^{5/2}/(4√2).
- Interior rows: the defect is 0. The truncation acts only through the outer rows.

## 4. Which norm D17 / E_m is stated in (FFP †4). Answer
D17 is a **per-mode scalar statement** and uses no norm: res_n is the relative residual of the r∂_r-row on the exact φ-mode
K_n(μr)e^{inθ}, and it is θ-independent. E_m is the forcing of the Riccati ODE for res_m, and |res_m| ≤ ρ ≈ sup|E_m|/(2(1−θ_param))
(d17_riccati.py). FF's value (m⁴/4 + 13m²/8 + m⁴/4z²)/z³ equals |E_m|z², so as a bound on |res_m| it is conservative by about 2×.
As a row operator, D17 is the Fourier multiplier diag(res_n) on the wake-weighted trace. Its norm in each convention is:
- (i), (ii) mode-sup: max_n|res_n| ≤ 5.37e-6
- (iii) θ-sup with ℓ¹ amplitudes: ≤ max_n|res_n|
- (iv) θ-sup with ℓ∞ amplitudes: ≤ Σ_n|res_n| ≤ 2.87e-5 (full sum) or 1.27e-4 (FF crude)

**FF_CONSTANTS' ε_ω ≤ 1.3e-4 is the (iv)/θ-sup value.** It dominates every other convention, so FFP's use of it under (i) is valid
but about 24× pessimistic. The inequality chain is sound. The label "(i)" in FFP §3 for the sum is the only inaccuracy.

## 5. η_in, with the conversions explicit
  **η_in = b_in·(ε_ω + ε_ψ)·κ_a,   κ_a = 1 (X includes max|a_n|; κ_a = 2 if only the nodal weighted trace is kept),
  ε_ω = 5.37e-6 (or the conservative 2.87e-5 / 1.27e-4), ε_ψ = 7.42e-3,   so ε = 7.43e-3 at z = 2500.**
At Re_c (z = 2320): ε_ψ × 1.118 → 8.30e-3, and ε_ω × 1.25 → 6.7e-6.
The Neumann series closes (η_in < 1) iff b_in < 134.6. η_in ≤ 1/2 needs b_in ≤ 67. With the indicative b_in = 29.3†: η_in = 0.218, and
‖(T_R + Δ)⁻¹‖ ≤ 37.5. That number is conditional on b_in, see below.

**What b_in must bound, exactly.** b_in ≥ ‖T_R⁻¹‖_{Y→X} = ‖D_X T_R⁻¹ B_Y‖_∞ (max row sum), where
  B_Y = blockdiag( R²·I on interior ψ rows, diag(1/w) on interior ω rows, R²·S_ψ on the outer ψ row, diag(rs_j e^{−z(1−cosθ_j)})·S on the outer ω row ),
  S = [sin mθ_j]_{j, m≤M} (sine synthesis), and
  D_X = rows [ I/R² on ψ ; diag(w) on ω ; the analysis map a(·) = S^{+}·diag(e^{z(1−cosθ_j)}) on ω_{Nr−1,·} ; c_D on D ].
Practical form: assemble the CONJUGATED operator in the variable ω̃ = wω. That is Oseen conjugated by e^{λ(r−x)}. Its coefficients
are O(λ), and nothing overflows. With the drag column exact, in Fix(S), at ν = 0.04, on the orbit's mean flow v̄₀, and with the
Higham-γ defect of d5fast. This is the k = 0 row of the coupled certificate in THIS norm.

## 6. Caveat: b_in in this norm is probably NOT O(30). This is estimated, not proved
(a) Proved (triangle inequality): e^{λ(|x|−x₁)}·e^{−λ(|x−y|−(x₁−y₁))}·e^{−λ(|y|−y₁)} ≤ 1. So conjugating by w does not enlarge the
    free Oseen Green function. The pure ω–ω transport part of T_R⁻¹ stays O(1) in the weighted norm.
(b) The ψ → ω coupling u(ψ)·∇ω₀ enters the weighted ω rows with coefficient w·|∇ω₀|, while ψ is unweighted. At the front of the
    cylinder, w = e^{λ·2·0.5} = e^{12.5} ≈ 2.7e5, and ∇ω₀ there is O(1–100) (boundary layer). **So b_in ≳ 1e5 is expected**, and then
    η_in ≫ 1.
(c) This cannot be removed by re-centring the weight. Any weight φ with bounded conjugated Green function must satisfy
    φ(x) − φ(y) ≤ λ(|x−y| − (x₁−y₁)). For φ(R,π) ≈ 2z, as the a_n-conversion needs, this forces φ(front) ≥ λ, so a loss of e^{λ}
    remains either in b_in or in κ_a. This is an argument sketch, not a proof.
Interpretation: every amplitude-based convention (i)–(iv) loses the cancellation among the large a_n of a field that is generated
upstream near the body. The true defect of such a field is not large, because the ψ-defect integrates only the wake. Repair (open,
mathematical): bound Δ∘(exterior Oseen potential) directly as an integral operator on the interior source density, without passing
through a_n. In other words, a Lemma P for a translated Oseenlet at |y| ≤ R₀, uniform in y, with weight e^{−λ(|y|−y₁)} replaced by 1.

## 7. Status
- VERIFIED: the norm in §2 is explicit, and it is convention (i). q2 ≤ 0 and |rs| ≤ 1 at k = 0. The ω defect is a diagonal multiplier on the
  weighted trace (from D17's θ-independence). D17 is norm-free per mode. FF's 1.3e-4 is the (iv) value and is valid a fortiori.
  ε_ω^{(i)} = 5.37e-6. ε_ψ^{(i)} = 7.42e-3. The formula and constants for η_in.
- CONDITIONAL: D17's |res_m| ≤ FF formula (by ρ ≤ |E|/(2(1−θ)), conservative by about 2×, taken from d17_riccati). Lemma P and hypothesis H.
  s_src enclosure (FFP †3). Aliasing of m > M (FFP †2, residual budget). One-sided FD ∂_ξ in the outer rows (discretization, not truncation).
- ESTIMATED / OPEN: b_in in this norm, and the likely e^{12.5} obstruction of §6, which would make η_in fail in every amplitude
  convention. The source-based Lemma P of §6 is the next mathematical item.
- No computation proposed. A b_in run in this norm is not certain to close anything, given §6.

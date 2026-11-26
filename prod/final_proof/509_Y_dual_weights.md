# 509 — dual-norm weights of Y (R = 60): what is rigorous, what remains

Y := ‖R‖_{V′}, V = H¹₀ divergence-free velocity, ‖v‖_V = ‖∇v‖ (doc 494). For v = ∇^⊥φ with φ ∈ H²₀(exterior) we have
⟨R, v⟩ = ∫∫ r_ω φ, where r_ω is the strong vorticity residual, and ‖∇v‖ = ‖D²φ‖ = ‖Δφ‖ (exact for H²₀). yest (doc 495) splits r_ω into
three pieces. Here is the status of each piece's weight.

## 1. In-band, radial: rigorous up to C_I
Galerkin orthogonality against gal's test space (full in θ and t inside the band), together with ‖φ − P_hφ‖ ≤ (h/πp)²‖∂_r²φ‖ ≤ (h/πp)²‖Δφ‖
(Babuška–Suri type constant for the C¹ element space, still to be cited precisely). Value at R = 60: 2.83e-6, with exact quadrature (doc 508).

## 2. m-tail (|m| > M): weight (r/m)² is RIGOROUS
**Lemma.** For φ_m ∈ H²₀(1, ∞; r dr) with Δ_m = ∂_r² + r⁻¹∂_r − m²/r², and A = ∫|φ|² r⁻³ dr, B = ∫|φ′|² r⁻¹ dr:

  ‖Δ_mφ‖² = ‖Lφ‖² + m⁴A + 2m²(B − 2A),

where L = ∂_r² + r⁻¹∂_r. This uses −Re⟨Lφ, φ/r²⟩ = B − 2A, which follows from φ(1) = 0 and integration by parts. Hence
‖(m²/r²)φ_m‖ ≤ (1 − 4/m²)^{-1/2} ‖Δ_mφ_m‖. Pairing mode by mode,

  |⟨Q_M r_ω, φ⟩| ≤ (1 − 4/129²)^{-1/2} [Σ_{|m|>M} ∫ (r/m)⁴ |r_{ω,m}|²]^{1/2} ‖Δφ‖.

This is exactly yest's weight (wq = (r/m)²). **The m-tail 1.98e-4 is a rigorous V′ bound**, times 1.0001, with quadrature already exact (doc 506).

## 3. k-tail (|k| > K): yest's figure 6.2e-6 is NOT a V′ bound
It is unweighted. Pairing with φ needs a weight.
- For |m| ≥ 3 the Lemma applies and gives (r/|m|)² weights with factor (1 − 4/m²)^{-1/2}. Measured (KTW=1): **9.6e-6**, rigorous.
- For |m| ≤ 2 we need ‖r^{-2}φ_m‖ ≤ C_m ‖Δ_mφ_m‖.
  - m = 2: the identity plus the weighted Hardy inequality A ≤ B (a = −1, sharp constant 1) give 8A ≤ ‖Δ₂φ‖², so ‖φ₂/r²‖ ≤ 0.354‖Δφ‖.
  - m = 0, 1: the same route degenerates, because the Hardy constant 1 is sharp. These need either a sharper argument (Green's function
    estimate, or pairing in a different weight r^{-β}, β < 2) or computed constants.
  - The relevant data norm is [∫ r⁴ |r_{ω,k,m}|²]^{1/2} over |k| > K, |m| ≤ 2: **8.3e-5**. Its unweighted norm is 7.5e-8, so the r² weight is what makes it large.
  - So the low-m k-tail contributes **C_{0,1} × 8.3e-5**. With C ~ 1 it is comparable to the m-tail.

## Status
Y(R = 60) ≤ 2.83e-6 (radial, C_I pending) + 1.98e-4 (m-tail, rigorous) + 9.6e-6 (k-tail, |m| ≥ 3, rigorous) + C₀,₁ · 8.3e-5 (open)
+ weak-residual term (about 1e-7). **Open lemma: C₀ and C₁**, the r⁻²-weighted Green's bounds for m = 0 and m = 1 on (1, ∞) with
double Dirichlet data at r = 1. Alternatively, raise K. The |m| ≤ 2 part of the k-tail falls with K.

## 509c — the |m| ≤ 2 k-tail closed by a Green's-function dual
No Hardy constant is needed. ‖g‖_{(H²₀)′} = min{‖h‖ : Δ_m h = g distributionally}. Because r_ω is supported in r ≤ 60, *any* h with
Δ_m h = g gives an upper bound. Take h(r) = ∫_r^{60} G_m(r,s) g(s) s ds, with h(60) = h′(60) = 0, where
G_0 = s log(s/r) and G_m = (s/2m)[(s/r)^m − (r/s)^m]. The bound is ‖h‖ in the same Parseval norm yest uses (yest KTW=1, 509c line).

| NG | m=0 | m=1 | m=2 | total |
|---|---|---|---|---|
| 2 | 5.7e-7 | 1.2e-6 | 9.8e-6 | 9.9e-6 |
| 4 | 1.1e-6 | 2.8e-6 | 2.7e-5 | 2.8e-5 |

This is **not yet quadrature-converged**: NG 2→4 moves it ×2.8. Unlike the m-tail, the k-tail residual is rough inside elements. Another route for
m = 2 is the L² lemma: 0.354 × (r²-weighted data), which gives ≤ 2.9e-5 at NG = 2. Two more gains are available: the m = 2 bound is not
optimal, since adding a c·r⁻² homogeneous term would lower it, and the 509b pointwise (L¹) route is far too lossy at 7.4e-4. Either way the
low-m k-tail is O(1e-5), an order below the m-tail.

**Y(R = 60) ≈ 2.0e-4, rigorous up to C_I and k-tail quadrature convergence. It is dominated by the rigorous m-tail 1.98e-4.**
Remaining for rigor: (i) converge the k-tail quadrature at NG 8, or bound it on an element-exact rule; (ii) cite C_I.

## 509d — low-m k-tail settled
Two corrections to 509c:
- For m = 2, add the optimal homogeneous term c·r⁻² on [1, ∞), with its tail beyond 60 counted. This takes m = 2 at NG = 4 from 2.7e-5 to **6.2e-7**.
- Redo the Green integral with element-wise Legendre interpolation of g (200 points per element) and the separable kernel, using exact cumulative
  integrals. This **agrees with the node sum** at each NG, so the Green quadrature is not the problem.

| NG | m=0 | m=1 | m=2 | total |
|---|---|---|---|---|
| 4 | 1.1e-6 | 2.8e-6 | 6.2e-7 | 3.05e-6 |
| 8 | 2.9e-9 | 7.1e-9 | 2.3e-9 | 8.0e-9 |

The unweighted norms barely move with NG (7.5e-8 → 7.2e-8), but the Green dual collapses. The dual only sees the low radial moments of g, and
those sit at quadrature/aliasing noise level. They cancel as the sampling is refined. So the honest bound is **≤ 3e-6** (the worst
resolved case), and the true value is probably about 1e-8.

## Y(R = 60), all pieces in V′
| piece | value | status |
|---|---|---|
| radial in-band | 2.83e-6 | C_I to cite |
| m-tail | 1.98e-4 | rigorous |
| k-tail, \|m\| ≥ 3 | 9.6e-6 | rigorous |
| k-tail, \|m\| ≤ 2 | ≤ 3e-6 | Green dual |
| **total (linear sum)** | **≤ 2.14e-4** | |

The only open item is citing C_I. Y is m-tail-limited, so further progress means M > 128 or a better lift (ML = 256: about 1.35e-4).

## 509e — C_I computed, not cited
Test function: v = C² quintic Hermite on each element, with data (φ, φ′, 0) at the nodes, plus the L²-best bubbles (degree p). Two properties follow.
- **v lies in gal's radial space.** The space is C² piecewise degree p with ψ = ψ_r = 0 at r = 1, and v matches φ, φ′ at the nodes. Any
  common value is allowed for the second derivative, and I take 0.
- **e = φ − v and e′ vanish at every node.** So the edge-jump terms of the residual pair with zero, and **η_G drops out exactly**.

The constant is computed on the reference element:

  C(p) = sup ‖e‖/‖φ″‖ on [−1, 1].

It is a finite SVD in a Legendre basis for φ″, stable from N = 70 to N = 90 (scripts/a412/ci_const.py).

| p | C(p) | vs old guess (2/πp)² |
|---|---|---|
| 5 | 0.196 | ×12 |
| 8 | 0.0231 | ×3.6 |
| 10 | 0.01029 | **×2.54** |
| 16 | 0.0029 | ×1.8 |

Per element, ‖e‖_{L²(r dr)} ≤ C(p)(h/2)²√(b/a) ‖φ″‖_{L²(r dr)}. Also ‖∂_r²φ‖ ≤ ‖D²φ‖ = ‖Δφ‖ on H²₀.

**So the old (h/πp)² weight was optimistic by a factor of 2.5.** With the exact constant at p = 10, NG = 12, the radial piece is **6.78e-6** (was 2.83e-6).
This is still about 3% of Y.

## Y(R = 60), final
| piece | value |
|---|---|
| m-tail | 1.98e-4 |
| k-tail, \|m\| ≥ 3 | 9.6e-6 |
| radial | 6.8e-6 |
| k-tail, \|m\| ≤ 2 | ≤ 3e-6 |
| **total (linear sum)** | **≤ 2.18e-4** |

There is no cited constant left. Fully rigorous would still need: C(10) in interval arithmetic (a 90×6 SVD, easy), and outward-rounded quadrature.

## 509f — C(10) made rigorous
Split φ″ = g_low (Legendre n < 90) + g_high (n ≥ 90).

**Low part.** Every quantity is a polynomial of degree ≤ 92. A 200-point Gauss rule (exact to degree 399) evaluates it exactly, so σ = 0.01029376 up
to float64 rounding (about 1e-14).

**High part.** For n ≥ 2, ∫P_n = 0 and ∫(1−x)P_n = 0, so the Hermite data vanish and e = (I − Q) I₂ g_high. Here I₂ (the double integral) is
tridiagonal in normalized Legendre polynomials. Its coefficients are 1/((2n+1)(2n+3)), 2/((2n−1)(2n+3)) and 1/((2n+1)(2n−1)), which by the
Schur test give τ ≤ 1.22e-4.

**Combine.** ‖e‖ ≤ σ‖g_low‖ + τ‖g_high‖ ≤ √(σ² + τ²)‖g‖, so **C(10) ≤ 0.0102945**. The radial piece is unchanged: 6.78e-6 × 1.0001.

## 509g — gal re-solved with the explicit ML = 256 lift (smooth windows)
Setup: seed R60_4 − L, GAL_WAKELIFT = lift60_w (CW 12, σ 3.5/7.9), same g (g60_mid), no W pass.

Newton converged in 4 iterations: |R| = 1.9e-6, **Ω = 0.3831569** (was 0.3831586), Cd = 1.405208.

Y in V′ (NTH 1536, NG 4):

| piece | value |
|---|---|
| m-tail | **1.69e-4** (was 1.98e-4) |
| k-tail, \|m\| ≥ 3 | 9.4e-6 |
| radial | 8.3e-6 |
| k-tail, \|m\| ≤ 2 | 3.2e-6 |
| **total (linear sum)** | **≤ 1.90e-4** (was 2.18e-4) |

**Reading.**
- **The m-tail gain is small.** The no-resolve split predicted 1.32e-4, but Newton re-equilibrates. gal's M = 128 correction picks back up most of the sharp
  content that the lift carried. Net gain is only 13%. That confirms the m-tail is the M = 128 truncation of the gal-part products, not lift resolution.
- **Ω moved by 1.7e-6.** This exceeds the ±1e-6 coupled band. g was not re-coupled, and the lift changes W's interface trace consistency. A W pass
  with the lift would be needed before quoting Ω from this orbit. **Ω* stays 0.3831586 ± 1e-6 from R60_4, now with a caveat**: the lift choice moves Ω by about
  2e-6 at fixed g, so the true Ω uncertainty is ≈ 2e-6 until the coupled loop is closed with the lift.
- **The lift lever is exhausted.** Y ≈ 1.9e-4 is the floor with M = 128.

## 509h — coupled loop closed with the ML = 256 lift
Fold: state + L (LSQ residual 8e-8), then the W pass (HMODE = c, RHS 45, 52, 60, HD 1). Then gal with the explicit lift.

| step | g | max\|F_A\| | Ω (gal) |
|---|---|---|---|
| 509g | g60_mid | — | 0.3831569 |
| W pass 1 | → F₁ | 1.45e-5 | |
| gal at midpoint g + F₁/1.94 | | | 0.3831591 |
| W pass 2 | → F₂ | 9.9e-6 | 0.38315910 |
| gal at secant g + F₁/3.0 | | | **0.3831589** |

- **F₂ ≈ −0.54 F₁ + 43% perpendicular.** With the lift folded explicitly, the oscillating mode is λ ≈ −2.0, not −0.94, so the midpoint overshoots. The secant
  factor along F₁ is 1/(1 − λ) ≈ 1/3.0.
- **Ω is not linear across these runs.** The 509g value at g60_mid (0.3831569) was reached from a seed 4 Newton iterations away. The two later runs are 1 iteration
  each, with |R| ≈ 2e-6. That spread is solver-tolerance level, not coupling.
- **Interface mismatch is now 1.1e-6** (was 2.7e-5 without the lift).

**Ω* = 0.3831588 ± 1e-6** (St = 0.1219633, Cd = 1.405213). This is consistent with the lift-free 0.3831586, so **the ±1e-6 band survives the lift change.** The 509g
shift of 1.7e-6 was a fixed-g artefact.

Y on this orbit is as in 509g: ≤ 1.9e-4.

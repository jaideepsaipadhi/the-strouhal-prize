# 464 — Near-field count with the radial tail closed: N̄ = 110

This closes item 1 of 463 analytically.

## Approximation space and projection constant

Fix a Fourier mode m. Let H_m be the span of r^{±m} (for m = 0, the span of 1 and log r). Clamped functions are exactly those with Δψ ⊥ H_m in L²(r dr).

Define V_h := Δ_m^{-1} Π_{H_m}^⊥(P_n), where P_n is the polynomials of degree ≤ n.

Let e be D-orthogonal to V_h and put f := Δe. Then f ⊥ Π^⊥ P_n, and f ⊥ H_m automatically, so f ⊥_{r dr} P_n. Hence

‖∇e‖² = −∫ f (e − q) r dr ≤ ‖f‖_r · √b · (b−1)/(2(n+1)) · ‖e′‖_r.

The last step uses Legendre's Jackson bound, ‖u − Π_n u‖ ≤ ‖u_z‖/(n+1). This gives

**C_h = √b (b−1) / (2(n+1))**,

which is independent of m.

## Three-way Young split

Split the function into three parts:
- A: the head;
- B: the V_h-tails, together with all of m ≥ M_p;
- E: the e-parts.

The pointwise bound used is |a+b+c|² ≤ (1+η)(1+ε)|a|² + (1+η)(1+1/ε)|b|² + (1+1/η)|c|². Apply it both in the strain term and in δ·b. D splits exactly, since e is D-orthogonal to V_h and the modes are Fourier-orthogonal.

The resulting conditions on each part:

- **E (scalar):** ν ≥ (1+1/η)(s_max + δ) C_h². At η = 0.05 and n = 1040 this reads 0.0388 ≤ 0.04, so it holds.
- **B, m ≥ M_p:** reduce to Dirichlet modes via u_± = (∂x ± i∂y)ψ, which carry modes m±1, then substitute v = y/√r. The condition becomes the pointwise check ν((m−1)² − ¼)/r² ≥ (1+η)((1+1/ε) s̄(r) + δ) for all r. This holds from **M_p = 80**.
- **B, m < M_p:** a 1-D matrix check on buckling modes k > K_m in V_h. K_m = 51 at m = 0, 28 at m = 20, 14 at m = 40, 1 at m = 72, and 0 from m = 73 on. The tightest margin is 1.3e-3, at m = 53.
- **A:** a 2-D dense problem of dimension 2979 (|m| ≤ 72), with inflation (1+η)(1+ε) = 1.26 and threshold (1+η)δ = 0.0525. **N̄ = 110**. The lowest eigenvalue is −0.343 and the next one up is 0.0536.

## What remains for this count (interval rigor only)

1. Make V_h exact. Right now Δ^{-1}g_j is a degree-1440 Galerkin solve. For the interval version, use the Euler-operator structure: r²Δ_m preserves polynomial degree. So the exact particular solution can be built in a degree-graded basis, adding r^{±m} and log terms at the resonance k = m.
2. A rigorous upper envelope for the strain, both s and s̄(r). This waits on the orbit-sup enclosure. The current guard is 2% plus a neighbour-max envelope.
3. Interval LDLᵀ inertia for the head, and interval Cholesky for the 85 tail matrices.

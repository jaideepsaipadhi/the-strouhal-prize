# 491 — stage 3: what has to be bounded, and the one first-order hazard

## The three error sources in a computed column Φ·e
1. **Trajectory defect** d(s) = W′(s) − L(t₀+sH)W(s) on each step.
   - W(s) is the Lobatto polynomial, with float coefficients taken as exact dyadics.
   - The time dependence e^{ikΩt} is handled per step by a Taylor polynomial in s plus an interval remainder. |k|ΩH ≤ 0.15 at H = 0.04 and |k| ≤ 10, so degree 8 gives a remainder of about 1e-13.
   - So d(s) is an exact polynomial in s with S-valued coefficients. sup_s‖d(s)‖_X is bounded by its Bernstein coefficients, using an exact Chebyshev Gram matrix in r and Parseval in θ.
   - The wall vorticity is a Lagrange multiplier, so d is measured after projecting onto the subspace with ψ_r(1) = 0. Interpolating the wall row as a polynomial costs about 100× in the defect (489, DIT = 1).
   - Float level: 1e-8 relative (489).
2. **Tail coupling** (I − Π_S)LΠ_S and Π_S L(I − Π_S). These enter at second order (490).
3. **Operator error** δL = (collocation operator) − Π_S L_ū Π_S. This is first order.
   - It arises because integ1 samples ū on the grid and multiplies pointwise, so the part of ū × w beyond the grid aliases back into S.

## Budget
- Column length: τ ≈ 220 (K ≈ 13.4 periods). Growth G ≈ 33 (472).
- Column error ≈ τ·G·(sup‖d‖ + ‖δL‖) + O(E²τ³).
- The certificate's tightest margin is cert_near: next eigenvalue 0.1065 against threshold 0.105, i.e. 1.4e-3 relative. The Woodbury margins are not yet tabulated per column, so this is the working ceiling.
- (1): 1e-8 × 7e3 ≈ 7e-5. Inside the ceiling with 20× room.
- (3): needs ‖δL‖ ≲ 1e-8 for the same room. Whether collocation meets that depends on how smooth ū is.

## Finding: ū has a non-smooth shell at r ≈ 13.5–15
θ-content of ∇Ω at |m| ≥ 100 by radius (max over harmonics):

| r | 15.0 | 14.6 | 13.5 | 11.9 | ≤ 9.9 |
|---|---|---|---|---|---|
| ∂_rΩ | 1e-6 | 4e-7 | 3e-9 | 4e-18 | roundoff |
| (1/r)∂_θΩ | 4e-6 | 1e-6 | 1e-9 | 1e-17 | roundoff |

- For r < 12 the orbit is analytic in θ to roundoff.
- The plateau of 1e-7 to 1e-6 in the θ-spectrum (490) lives entirely in the outer shell, where gal's core joins its wake-lift patch ("G12:7", "Z~40:48"). The join is not a circle, so circles of constant r cross it and pick up slowly decaying θ-content.
- With collocation, this content aliases into S at about 1e-6, giving ‖δL‖·τ·G ≈ 7e-3, which breaks the ceiling.

## Remedy (mathematical, not more resolution)
Use **Galerkin products** instead of collocation. Compute Π_S(ū · w) by quadrature on a grid fine enough for the products' polynomial/trig degree, with ū evaluated exactly from its gal representation at the quadrature nodes. Then:
- δL is only the quadrature error of a smooth (S-degree) × ū integrand, controlled by ū's tail beyond the quadrature degree. In r < 12 that is roundoff.
- In the shell, ū's slow θ-decay costs a quadrature error that falls only algebraically. Either use a quadrature grid 4× denser in θ in the shell only, or split the shell integrals at gal's patch boundaries, where ū is smooth piecewise and Gauss quadrature is exact up to its own degree.
- Everything that Galerkin does not capture is (I − Π_S)L_ūΠ_S, which is second order (490).

Splitting the shell integrals at the patch boundaries is the clean version. It is the same per-cell exact-quadrature idea that fixed cert_near's envelope integrals (487), so the machinery exists.

## Order of work
1. Galerkin product with patch-split quadrature in the shell, as a float build. Check: ‖δL‖ ≲ 1e-10 against a 4× θ-refined reference.
2. Exact defect polynomial plus Bernstein bound, at first in float, to confirm 1e-8.
3. Interval/rigorous versions of both, then the tail bounds E_S and E_S′ from θ-split envelopes.

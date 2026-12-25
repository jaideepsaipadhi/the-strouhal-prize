# 907 — A multiplier that follows the flow: about twenty dangerous directions instead of thousands

**Status.** Theorem D′ and Lemma M are proved below. Everything else is floating point or a sketch, and is marked as such.
This replaces 906 §§3–6. 906's estimate of 1,000–2,000 solves becomes about 20–25, and its Lemma J should no longer be needed.

## 1. The idea
906 tested the linearised equation with u itself. That treats every disturbance the strain could feed as dangerous.
But a disturbance only keeps growing if it stays *frozen into the flow*. If it slips relative to the fluid, transport averages the growth away, and 906 does not see this.
So test with u plus a small multiple of its rate of change along the flow. The slipping disturbances then pay for themselves.

## 2. Lemma M (the multiplier identity)
Let Ū be a T-periodic divergence-free flow in a domain, zero on the walls. S is its strain, W its vorticity, D_t = ∂_t + Ū·∇.
Let L u = D_tu + u·∇Ū − νΔu + ∇p, with adjoint L*z = −D_tz + (∇Ū)ᵀz − νΔz + ∇q.
For a divergence-free z that vanishes on the walls put

  𝓛z = D_tz − z·∇Ū  (the Lie derivative of z along the flow).

**Lemma M.** If z = ∇^⊥ψ, then 𝓛z = ∇^⊥(D_tψ). So 𝓛z is divergence-free, and it vanishes on the walls. For constant ε:

- ⟨Lu, u + ε𝓛u⟩ = ν‖∇u‖² + ∫u·Su + ε(‖D_tu‖² − ‖u·∇Ū‖²) + εν𝒱(u)
- ⟨L*z, z − ε𝓛z⟩ = ν‖∇z‖² + ∫z·Sz + ε(‖D_tz − Sz‖² − ¼∫W²|z|²) − εν𝒱(z)

with |𝒱(z)| ≤ ∫(2|S||∇z|² + |∇²Ū||z||∇z|).

*Proof.*
1. ∇^⊥(D_tψ) = D_t∇^⊥ψ + (∇^⊥Ū_j)∂_jψ. Since ∂₁ψ = −z₂, ∂₂ψ = z₁ and div Ū = 0, the last term is −z·∇Ū. On a wall z, ∂_tz and Ū vanish, hence so does 𝓛z.
2. D_t is antisymmetric, so ⟨D_tu + u·∇Ū, u⟩ = ∫u·Su. Also ⟨D_tu + u·∇Ū, D_tu − u·∇Ū⟩ = ‖D_tu‖² − ‖u·∇Ū‖²: the cross terms cancel.
3. For L* write z·∇Ū = (S + A)z and (∇Ū)ᵀz = (S − A)z with A antisymmetric, |Az|² = ¼W²|z|². Then
   −⟨−D_tz + (S−A)z, D_tz − (S+A)z⟩ = ‖D_tz‖² − 2⟨D_tz,Sz⟩ + ‖Sz‖² − ‖Az‖².
4. Viscous term: 𝓛z = 0 on the walls, so ⟨−Δz,𝓛z⟩ = ∫∇z:∇𝓛z, and ∫∇z:D_t∇z = 0. What is left is
   𝒱(z) = ∫∂_kŪ_j∂_jz·∂_kz − ∫∂_kz·∂_k(z·∇Ū). ∎

`identity.py` confirms both formulas to 12 digits on random space-time periodic fields. When ε depends on position there are extra terms with ∇ε; the code keeps all of them.

**No cut-off is needed at the cylinder**, because fluid at the wall does not move. The rule for ε is that ε|S| stays a fixed small fraction. So ε is small at the wall and grows downstream.

## 3. Theorem D′ (forward certificates, and only a right inverse)
The certificates of 906 were adjoint solves. The solver's adjoint fields do not satisfy no-slip, so they cannot be used. Applying the argument to L* turns them into forward solves and also removes two gaps.

**Theorem D′.** Let ‖·‖_Z and ‖·‖_𝒴 be norms on a space 𝒟 of smooth test fields and on their images L*z. Suppose for all z ∈ 𝒟:

- **(A)** ⟨L*z, Jz⟩ ≥ ‖z‖_Z² − Σβ_ie_i(z)² (finitely many i, β_i > 0);
- **(B)** x_i are fields with ⟨L*z, x_i⟩ = e_i(z) + ρ_i(z), that is, Lx_i = e_i + ρ_i;
- **(C)** Σβ_iρ_i(z)² ≤ R²‖z‖_Z² with R < 1;
- **(D)** |⟨g,Jz⟩| ≤ j‖g‖_𝒴‖z‖_Z and Σβ_i⟨g,x_i⟩² ≤ ζ²‖g‖_𝒴² for g = L*z.

Then ‖z‖_Z ≤ C‖L*z‖_𝒴 with C = [b + √(b² + 4(1−R²)ζ²)]/(2(1−R²)), b = j + 2ζR.
Hence for every f ∈ Z′ there is u ∈ 𝒴′ with Lu = f (tested against 𝒟) and ‖u‖_𝒴′ ≤ C‖f‖_Z′. If the norms are Hilbertian, u can be chosen linear in f.

*Proof.* Put g = L*z, y = ‖z‖_Z, F = ‖g‖_𝒴. By (B), e_i(z) = ⟨g,x_i⟩ − ρ_i(z). Insert this in (A) and use Minkowski: y² ≤ jFy + (ζF + Ry)². This quadratic inequality gives C.
The map L*z ↦ f(z) is then well defined and bounded by C‖f‖_Z′ on the range of L*. Hahn–Banach (or orthogonal projection) extends it to a functional u. ∎

**What this removes.**
- *Fredholm index.* 906 needed L onto as a separate fact. Here it is the conclusion. A right inverse 𝒜, L𝒜 = I with L = DF(ū), is enough for existence. Iterate u ↦ u − 𝒜F(u) on the affine space ū + range 𝒜. It maps this space into itself, and there 𝒜L = I, so the usual contraction estimate applies.
  A fixed point has 𝒜F(u) = 0, so F(u) = L𝒜F(u) = 0.
- *Phase condition.* The unknown frequency enters as (u,δ) ↦ Lu + δ∂_tū. Its adjoint is z ↦ (L*z, ⟨∂_tū,z⟩), and certificates are pairs (x_i,δ_i). No phase condition is used.

## 4. How many dangerous directions are there?
"Dangerous" means: negative directions of ⟨L*z,Jz⟩ − ην‖∇z‖² with η = 0.3. All in the orbit's symmetry class, real count, all harmonics coupled through the actual orbit, fields supported in r < 48.

| multiplier J | harmonics, angular orders | directions |
|---|---|---|
| J = 1 (906) | 4, 40 | 172 |
| derivative along the mean street speed, strength 0.4 / 0.6 | 4, 40 | 44 / 38 |
| same, strength 0.5, finer space | 6, 56 | 41 |
| Lemma M, first profile × 0.6 / 1 / 1.6 | 4, 40 | 31 / 24 / 18 |
| **Lemma M, ε ∝ 1/strain** | 4, 40 | **16** |
| **same, finer, also reserving 0.002‖z_k‖² for k ≠ 0** | 6, 56 | **17** |
| same as the last line, also reserving 20 % of ε‖D_tz − Sz‖² | 4, 40 | 21 |

- **Two independent methods agree.** Lanczos (`count2d.py`) and direct elimination of the whole form (`inertia2d.py`, no iteration) both give 24 in the same case.
- **The elimination is cheap and well conditioned.** 5 min at 4 harmonics (one core) and 18 min at 6 (two cores). The smallest scaled pivot is 0.04–0.06. This is the calculation a proof would repeat in interval arithmetic, and it fits this machine.
- **Beyond r = 48** I used cells frozen in x (`cell_mat.py`, ε = 0.04x, L² reserve included). Directions per unit length: 0.064, 0.048, 0.031, 0.020 and 0 at x = 56, 83, 114, 156 and 215. That adds about 5.

So the whole exterior flow has **about 20–25**.

## 5. The steady far wake is harmless
906 found a largest energy ratio of 4.5 at every x for k = 0. That mixed both symmetry classes. In the orbit's class (ψ odd in y) the ratio is 1.0: borderline, not large. The same multiplier with ε = e₀x removes it (`farmat.py`, Gaussian wake):

| x | e₀ = 0 | 0.01 | 0.03 | 0.06 |
|---|---|---|---|---|
| 48 | 0.98 | 0.27 | 0.23 | 0.19 |
| 200 | 1.01 | 0.18 | 0.11 | 0.07 |
| 1,000 | 1.02 | 0.07 | 0.03 | 0.01 |
| 10⁵ | 1.04 | 0.00 | 0.00 | 0.00 |

(Frozen x; the small viscous term of Lemma M, at most 4, 13 and 26 % of ν‖∇u‖² for the three strengths, is left out.)
With e₀ = 0.03 the form is at least ½ν‖∇u‖² + (0.0027/x)|u|² at every x tested. That norm has the same scaling as the L^{6/5} norm used for steady forces, so nothing is lost at infinity.
The cut at R₁ = 10⁴, the 0.71 contraction and Lemma J's constants g_j should therefore not be needed.

**A second route, with a bounded multiplier (leading-order calculation).** Test the steady equation with ∇^⊥(φψ/Ū₁). For any smooth m, with P = mŪ,

⟨Ū·∇v + v·∇Ū, ∇^⊥(mψ)⟩ = −∫∂_iP_jψ_iψ_j − ½∫(Ū·∇m)|∇ψ|² + ½∫ψ²[Δ(Ū·∇m) + m_xW_y − m_yW_x],
⟨−Δv, ∇^⊥(mψ)⟩ = ∫m|Δψ|² − 2∫m_ijψ_iψ_j + ½∫ψ²Δ²m.

Both are exact. They follow from curl(Ū·∇v + v·∇Ū) = Ū·∇ω + v·∇W and ∫Δψ X·∇ψ = −∫∂_iX_jψ_iψ_j + ½∫(div X)|∇ψ|².

With m = 1/Ū₁ the wake shear ∂_yP₁ vanishes identically. To leading order in the deficit d what remains is ν∫ψ_yy(ψ_yy + 3d_yψ_y + 2d_yyψ).
For ψ odd and d = A x^{-1/2}e^{−y²/4νx}, the last two terms are at most 1.55·ν(A/√(4ν)x)‖ψ_yy‖‖ψ_y‖ on the negative side (sharp constant computed, `lemmaF.py`).
A weight φ(x) that falls by only 4.1/X beyond X (2 % at X = 200) absorbs them.
This version is for x beyond about 300–500, where the street has died out, because m ≠ 1 breaks the cancellation between the mean flow and the street.

## 6. Certificates on the real flow
**First, sample modes** (single harmonics, from the plain form of 906). One pass of the coarse solver g1 (three for the first). The residual is measured independently, against the finest orbit (g6, 16 harmonics) and all no-slip test fields with |m| ≤ 272, in the dual energy norm (`cert.py`, `certres.py`):

| mode | worst wake mode, k = 1 | k = 2 | k = 3 | k = 0, x = 19 | k = 0, x = 6 | front boundary layer, k = 1 | k = 1, x = 10 |
|---|---|---|---|---|---|---|---|
| relative residual | 0.15 % | 0.08 % | 0.01 % | 0.12 % | 0.59 % | 0.53 % | 0.96 % |

**Then the complete set.** All 21 directions of the last line of §4's table, one forward solve each, about 2¼ min per solve (`cert_all.py`, `certres_all.py`).
The norm is ‖z‖_*² = 0.3ν‖∇z‖² + 0.002Σ_{k≠0}‖z_k‖².

| quantity | value |
|---|---|
| β_i | 5.5 down to 0.01 |
| ‖ρ_i‖_* (the functionals e_i have norm up to 1.83) | 0.019 to 0.168 |
| **R² (must be below 1)** | **0.034** |
| ζ, with ‖L*z‖ in L² | 663 |
| resulting bound: ‖z‖_* ≤ C‖L*z‖_{L²} | **C = 826** (674 if the certificates were exact) |
| size of the computed solutions per unit forcing, for comparison | 323 |

So **condition (C) holds with a factor of 30 to spare**, and the bound is within 2.6 of the size of the solutions themselves. The complete run took under an hour and a half.

*What this does and does not show.* It is the whole argument carried out at full scale on the disc, in floating point. The limits are:
- The test fields vanish at r = 48 and the x_i use frozen outer data. So this is solvability inside the disc, not yet for the exterior flow.
- (A) was checked on the space with 4 harmonics and angular orders up to 40.
- The constant j covers k ≠ 0 only. The steady part needs the weighted norm of §5.
- The bound is the crude one. For the final budget the slowest directions should be treated explicitly, as in 906's sharp form.

## 7. How much loss the proof can afford
From 904's budget, with Y = 4.1e-5 as in 904:

| bound on everything except the slowest direction | allowed Y | margin |
|---|---|---|
| 978 (measured) | 2.05e-4 | 5.0 |
| 2,000 | 1.33e-4 | 3.2 |
| 3,000 | 9.9e-5 | 2.4 |
| 5,000 | 6.6e-5 | 1.6 |
| 8,000 | 4.4e-5 | 1.1 |

So a crude but provable bound, up to 5 times the measured value, still closes.

## 8. Two of the gaps, on paper (sketches, not proofs)
**(a) The infinite part of (A).** Three facts reduce it to small computations.

1. *High angular orders (`tail1d.py`).* Replace the strain by its maximum s̄(r) over the circle and over time. Then the plain energy form splits into one radial problem per (k,m).
   For |m| ≥ 56 it stays ≥ 0.31·ν‖∇z‖² (0.47 for |m| ≥ 64). This is a one-dimensional check.
2. *Harmonics decouple from k = 8 on (`inertia2d.py` with `MEANK=k`).* Take Lemma M with the mean flow only, and charge the street's strain at its worst case.

   | harmonic alone | k = 0 | 1 | 2 | 3 | 4, 5, 7, 8, 13, 20 |
   |---|---|---|---|---|---|
   | dangerous directions, η = 0.3 | 7 | 14 | 8 | 6 | **0** |

   The street's transport ũ·∇z also has to be paid for. That needs a weaker multiplier (ε at 20 %) and a larger reserve (η = 0.6). Then k = 7 has 2 directions, and k = 8, 9, 11, 14 have none.
3. *Very high harmonics.* With 906's time-derivative multiplier and s̄(r), the radial problems stay ≥ 0.24·ν‖∇z‖² at k = 20 and 0.36 at k = 25 (all m tested, sup|ū| = 1.19).

So the plan for (A) on the disc is: one coupled elimination for |k| ≤ 7, one small elimination (under a minute) for each k from 8 to 20, and radial bounds for the rest.
Still to write: the cross terms between these pieces, and the interpolation constant in r.
In the coupled block the multiplier is ε𝓛P with P the projection onto the computed modes. That makes J a bounded operator, and (D) becomes trivial.

**(b) From the energy norm to the L^{6/5} norm at k = 0.** With ε = e₀x the form controls ‖x^{1/2}∂₁v‖₂. That is what 901's norm was missing: its product D₁∂₁v failed only by a logarithm. For the mean wake D = Ū₀ − e₁ in x > 10:
- ‖D₁∂₁v‖_{6/5} ≤ 0.41‖x^{1/2}∂₁v‖₂.
- v₂ is odd in y, so v₂ = −∫₀^y∂₁v₁, and ‖v₂∂₂D₁‖_{6/5} ≤ 0.60‖x^{1/2}∂₁v₁‖₂.
- ‖D₂∂₂v‖_{6/5} ≤ 0.18‖∂₂v‖₂ and ‖v₁∂₁D‖_{6/5} ≤ 0.24‖v‖₆.

(`steadyN.py`, Gaussian wake plus source flow.) So the steady force is bounded by the energy norm, with no contraction argument. The region near the body and the no-slip correction are not included.

**Sharper steady constants.** From ν‖∇v‖₂² = ⟨f,v⟩, Riesz rearrangement and Lieb's sharp inequality (`c2sharp.py`): ‖∇v‖₂ ≤ 4.71‖f‖_{6/5} and ‖v‖₆ ≤ 1.37‖f‖_{6/5} for the whole-plane Oseen system. 901 had 13.76 and 2.47.

## 9. What is left
1. **Certificates on the whole exterior.** The x_i above live on the disc with frozen outer data. For the real flow they must continue into the wake with Lx_i ≈ e_i there too. This needs a *linear* outer solver. Once it exists, the separate feedback operator T of 902–905 is not needed.
2. **The infinite part of (A)**: the cross terms and the radial constant of §8(a).
3. **(A) beyond r = 48** without freezing x, including the potential-flow region to the sides and upstream, where the strain is only 0.22/r².
4. **Energy norm to the norm of 901 at k = 0**: §8(b), to be completed near the body.
5. Interval arithmetic for the eliminations, the certificates' residuals and the error Y. Certified bounds for the strain, sup|ū| and Ω.

**Correction to 906.** It used sup|ū| ≤ 1.05 for the whole flow. The true value is **1.189**, at r = 1.94, 86° from downstream (`supu.py`). So 906's gain κ_k was 22 % too large and its counts were somewhat too low.
Beyond r = 48 the maximum is 1.049 to 1.050 (`supu.py` and the outer solution). So 901 and 905, which use 1.05 only there, are not affected, but 1.05 is only just enough and will need care when it is certified. Lemma M does not use this bound.

**Solver warning.** With `OPENBLAS_NUM_THREADS=2` the solver's own two-thread pool corrupts its triangular solves and returns garbage or NaN. It must be 1. That is this machine's default, so earlier runs are not affected. `cert.py` and `cert_all.py` now force it and check the residual.

## 10. Next
1. The linear outer solver, then the ~20–25 global certificates.
2. The cross terms in §8(a), on paper.

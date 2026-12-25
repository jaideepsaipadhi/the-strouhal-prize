# 906 — Certifying the inverse without a large factorisation: energy modes plus adjoint certificates

> **Superseded in part by 907.** (1) §4's estimate of 1,000–2,000 solves becomes about 20–25 with a better multiplier. (2) §6 mixed both symmetry classes: in the orbit's class the far-wake ratio is 1.0, not 4.5, and the same multiplier removes it, so **Lemma J is not needed**.
> (3) §3 used sup|ū| ≤ 1.05 for the whole flow; the true value is 1.19, so κ_k was 22 % too large and the counts somewhat too low. (4) The certificates should be forward solves (Theorem D′), which also settles surjectivity and the phase condition. Theorem D itself stands.

**Status.** Theorem D is proved below. It has been checked on a model problem, not yet run on the flow. All counts and times are floating point.
It is meant to replace the certified factorisation (about 400,000 unknowns) in item 1 of 905's list.
Lemma J (§6) handles the steady far wake, with constants still to be evaluated. Certificates defined on the whole exterior are open (§5).

## 1. Idea
Test Lu = f with u itself. Transport and pressure drop out, leaving ν‖∇u‖² + ∫u·S u, where S is the strain of the orbit.
The strain beats viscosity only on finitely many spatial shapes, the *energy modes*. Off them L is coercive, with no computation.
On them we need only the numbers e_i(u), and each is read off from f by one **adjoint** solve, L*z_i = e_i.
The solve may be inexact. Only its residual enters, and 1% is enough. No matrix is factorised or inverted with guaranteed arithmetic.

672 used the same coercivity but kept a critical block and a Neumann series, with the condition θ < 1. Here there is no Neumann series.

## 2. Theorem D
Let V be a real Hilbert space, a(u,v) = ⟨Lu,v⟩ a bounded form on V, and J a bounded operator on V with ‖J‖ ≤ j. Suppose:

- **(A) coercive off finitely many functionals:** a(u,Ju) ≥ α‖u‖² − Σ_{i≤N} β_i e_i(u)², with α, β_i > 0.
- **(B) adjoint certificates:** z_i ∈ V with a(u,z_i) = e_i(u) + ρ_i(u).
- **(C) smallness:** Σ β_i ρ_i(u)² ≤ R²‖u‖² with R² < α.

Let ζ² be the norm bound Σ β_i f(z_i)² ≤ ζ²‖f‖²_{V'}. If Lu = f then:

1. ‖u‖ ≤ y(‖f‖), the positive root of αy² = j‖f‖y + (ζ‖f‖ + Ry)². In particular L is injective with closed range.
2. If moreover f(z_i) = 0 for all i, then **‖u‖ ≤ j‖f‖ / (α − R²)**.
3. *(Sharp form.)* Let f = f₁ + f′, with f₁ the orthogonal projection of f onto the N-dimensional space dual to the z_i, so f′(z_i) = 0.
   Let g_i be an orthonormal basis of that space and Lx_i = g_i + s_i computed solutions. Then
   L⁻¹f = Σ⟨f,g_i⟩x_i − L⁻¹Σ⟨f,g_i⟩s_i + L⁻¹f′.
   The first sum is an explicit finite matrix, so its norm in any target norm is computed sharply. The second is ≤ (bound 1)·‖s‖. The third obeys (2).

**Proof.** By (B), e_i(u) = f(z_i) − ρ_i(u). Insert this in (A):
α‖u‖² ≤ f(Ju) + Σβ_i(f(z_i) − ρ_i(u))² ≤ j‖f‖‖u‖ + (ζ‖f‖ + R‖u‖)², by Minkowski. Since R² < α this bounds ‖u‖, which is (1).
If f(z_i) = 0, the last term is at most R²‖u‖², which is (2). (3) is linearity. ∎

**Surjectivity.** (1) gives injectivity and closed range. L is onto when it is Fredholm of index 0.
On a bounded domain that is standard (compact perturbation of a coercive form). On the exterior domain it must be shown for the L^c of §6; Lemma J then passes it to L. Not written.

**Phase and frequency.** The real system is (u,δ) ↦ (Lu + δ∂_tū, ℓ(u)) = (f,λ).
Take z_i with ⟨∂_tū,z_i⟩ = 0 and a(u,z_i) = e_i(u) − c_iℓ(u) + ρ_i(u). Then e_i(u) = f(z_i) + c_iλ − ρ_i(u).
Add one more certificate z_0 with a(u,z_0) = ρ_0(u) and ⟨∂_tū,z_0⟩ = 1. It gives δ = f(z_0) − ρ_0(u).
The proof is unchanged, with the extra term δ⟨∂_tū,Ju⟩ on the right.

## 3. Checking (A) for the flow
Write u = Σu_k e^{ikΩt} and let u′ be its k ≠ 0 part. Take Ju = u + Σ_k ε_k·i sgn(k) u_k e^{ikΩt}. Then:

- The time derivative gives +ε_k|k|Ω‖u_k‖², and viscosity gives nothing new.
- Transport costs at most M‖∇u‖‖(ε_ku_k)‖ ≤ θν‖∇u‖² + Σ(ε_k²M²/4θν)‖u_k‖², where M = sup|ū| (≤ 1.05, not certified).
- With ε_k = 2θν|k|Ω/M² the net gain is **κ_k‖u_k‖², κ_k = θν(kΩ)²/M²**.
- The strain term against Ju − u costs at most ∫|∇ū||u||(ε_ku_k)|. It is a factor of about 1 + ε_k on the strain, and ε_k ≈ 0.008k at θ = 0.3. **The counts below leave this factor out.**

So (A) holds once E contains, for each k, the modes where s(x) − κ_k beats (1−θ−η)ν|∇|², with s(x) = max_t|S(x,t)|.
Then α = ην, and β_i = ν(μ_i − (1−θ−η)). Since κ_k grows like k², no modes remain above some finite k. **That should close the infinite harmonic tail with no separate argument.**

## 4. Numbers
Best orbit (g6, K = 16), strain switched off smoothly between r = 40 and 48, outer edge left free (this overcounts). Angular orders ≤ 48.

| strain used | condition | energy modes |
|---|---|---|
| time mean | μ > 1 / 0.9 / 0.7 / 0.5 | 62 / 67 / 81 / 118 |
| snapshot t = 0 | same | 66 / 71 / 88 / 127 |
| worst case over all t, k = 0 | μ > 0.7 | > 260 (solver limit) |
| worst case, k = 1 | μ > 0.7 | > 260 (solver limit) |
| worst case, k = 2 | μ > 0.7 | 216 |

- The worst-case rows use θ = 0.3 with **no margin** (η = 0). A real run needs η > 0. With η = 0.14 the k = 2 count is already above 260.
  Counts for k ≥ 3 were not finished.
- A first version of the count gave 160+ modes with μ up to 1246. That was a bug: the stored orbit is the difference from (r − 2 + 1/r) sin θ, and I had left that flow out.
- The orbit's half-period symmetry halves every count. Summing over harmonics I estimate **1,000–2,000 adjoint solves** with this crude worst-case strain. This is an extrapolation.
- 904's Lanczos steps (one forward and one adjoint solve) took 320–350 s on g1, so about 3 min per solve, or **2–4 days on this 2-core machine**. They are independent, so they split across cores.

**Model check** (`scripts/a906/toy.py`: time-periodic advection–diffusion with a growth term, 2,160 unknowns, 135 energy modes, certificates spoiled on purpose):

| relative residual of each certificate | R²/α | bound (1) | bound (3) | true gain |
|---|---|---|---|---|
| 0 | 0 | 308 | 142 | 116 |
| 1% | 0.06 | 406 | **145** | 116 |
| 3% | 0.52 | 1085 | 208 | 116 |

## 5. What is not settled
1. **Steady part (k = 0) far downstream.** The structure is settled by Lemma J (§6). Its constants are not evaluated.
2. **The cut at r = 48.** The closure rows spoil the energy identity on the cut disc. Theorem D should be applied to the whole exterior flow.
   The certificates must then be divergence-free fields on the whole exterior, cut off smoothly. Since 1% suffices, crude cut-offs may do. An adjoint solver for the wake beyond 48 does not exist yet.
3. **The remainder in the proof's norm.** (2) gives H¹, and L² for k ≥ 1 with constant about 1/κ_1 ≈ 600 at θ = 0.3. The budget allows about 1,500 in total for everything except the slow mode, against 978 measured.
   Combined in quadrature that is about 1,150, *before* the step up to ‖Δu‖ and the sum over harmonics. It may cost part of the 4.6 margin.
4. **Verified eigenvalue counts for (A).** These are small symmetric problems, one per harmonic, with a scalar coefficient. Lower bounds of Liu type apply. Not done.

## 6. The steady far wake: cut the strain, not the domain
**Why something extra is needed.** The mean wake is self-similar: strain ~ 1/x, width w = √(4νx), local Reynolds number (deficit × w/ν) = 19.7 at every x.
In a parallel-strip model (`farmodes.py`) the largest energy ratio at wavenumber 0.5/w is 4.5, independent of x. So the k = 0 energy modes never run out. Up to a finite R₁ they are few:

| η | 48 < x < 2,000 | < 5,000 | < 10,000 | < 20,000 |
|---|---|---|---|---|
| 0 | 115 | 194 | 283 | 410 |
| 0.3 | 200 | 337 | 493 | 712 |

(Model counts, before using the mean flow's mirror symmetry. For k ≥ 1 the modes do run out: s ≈ (1 to 2)/x falls below κ_1 at x of several hundred to about 1,300.)

**Construction.** Let D = curl of ((1−χ) × stream function of the mean wake minus the free stream), with χ = 1 for r < R₁. D is divergence-free and lives in r > R₁.
Let Bu be the k = 0 field D·∇u₀ + u₀·∇D, and L^c = L − B. Only the mean-on-mean block changes.
L^c still has the energy identity, because ⟨D·∇u₀,u₀⟩ = 0. Its mean strain now has bounded support.
The remaining strain terms that involve u₀ carry one oscillating factor. By Cauchy–Schwarz they cost |S_k|²|u₀|²/κ_k, which decays faster than the critical rate 1/x. So L^c should have finitely many energy modes, and Theorem D is aimed at L^c.

**Lemma J.** Let O be the exterior Oseen operator at k = 0. Let N, N′ be the solution and force norms, and split forces into shells h = Σh_j. Suppose
- L^c is onto and N(v) ≤ Σ G_j N′((L^cv)_j),
- N(O⁻¹Bu) ≤ c₀N(u),
- N′( ((L^c − O)O⁻¹Bu)_j ) ≤ g_j N(u).

If q = c₀ + ΣG_jg_j < 1, then L is invertible and **N(u) ≤ ΣG_jN′((Lu)_j)/(1−q)**.

**Proof.** Put f = Lu and w = O⁻¹Bu. Then L^c(u + w) = f − Bu + Ow + (L^c − O)w = f + (L^c − O)w.
Hence N(u) ≤ N(w) + N(u+w) ≤ c₀N(u) + ΣG_j(N′(f_j) + g_jN(u)), which is the bound.
For L^c + tB with 0 ≤ t ≤ 1, the numbers c₀ and g_j are multiplied by t, so the bound is uniform in t. L^c is onto, so the method of continuity makes L onto. ∎

**What the numbers say.**
- c₀ is 901's tail number: 0.86 / 0.71 / 0.37 at R₁ = 5,000 / 10⁴ / 10⁵, taking c₁ = 1. That uses a wake model, a sharp cut and an uncertified c₁. At c₁ = 10 it is 1.11 / 0.88 / 0.42.
- So R₁ = 10⁴ works on paper but amplifies by 1/(1−q) ≥ 3.4. R₁ = 10⁵ costs only 1.6 but needs √10 times as many k = 0 modes, roughly 1,600.
  The better move is a sharper c₀. Its largest part is the ‖∂₂u‖₂ term, 0.56 of 0.86.
- **The g_j are not evaluated.** Forces near the body are hit by the large gains, so g_j must be tiny there. Only the pressure part of w reaches upstream, so I expect that.
  Near R₁ the gain should be Oseen-like and the product about c₀², which is not obviously small.
- The first hypothesis also needs the step from Theorem D's energy norm to N at k = 0. Not written.

## 7. Next
1. Sharpen c₀ and bound the g_j on paper. This is now the step that decides the cost.
2. Run a handful of real certificates on g1, including the worst energy mode, and measure the residual in H⁻¹.
3. Then the full set.

# Route B — remaining items reduced by structure (Sept 25)

## 1. Symmetry kills the lift/circulation item and halves the k = 0 problem

The Kármán orbit can be sought in the symmetric subspace

  S : (x₁, x₂, t) ↦ (x₁, −x₂, t + T/2)   (standard for the von Kármán street).

The base/mean flow is x₂-even. The NK map commutes with S, so it suffices to find a fixed point inside Fix(S). Existence there is existence.

In Fix(S):
- harmonic k odd is antisymmetric in x₂, and harmonic k even is symmetric;
- the k = 0 block therefore acts only on the **symmetric class**, and its data (the Reynolds stress Σ v_k v̄_k, a product of two same-parity fields) are symmetric;
- symmetric k = 0 fields have **zero lift and zero circulation** identically.

**Consequence.** The lift Oseenlet column, the Γ border, and the m = 0 circulation issue are all irrelevant. They vanish on Fix(S). The item is closed without code. As a bonus, every certificate in the ladder halves in size (half the angular modes).

## 2. Lemma C's multipole sum — explicit bound

In the symmetric class, the exterior field for compactly supported data is D·𝔒_drag plus exact Oseen multipoles.

**ω row.** The row is exact on 𝔒_drag by construction (the D-column fix). On each multipole m its residual is the closed-form D17 quantity:

  |E_m| z⁵ ≤ m⁴/4 + z²(m⁴/4 + 13m²/8) + … ,

so |E_m| ≲ m⁴/(4z³). With z = kR ≥ 11.6·100 ≈ 1.2·10³ and m ≤ Nt/2 = 24:

  Σ_m |E_m| ≤ 24 · 24⁴/(4·1.7·10⁹) ≈ 1.2·10⁻³.

**ψ row.** A multipole's non-harmonic ψ-companion at r = R is O(R^{−1/2}) times its amplitude. Multipole amplitudes at R decay like K_m(kR) relative to the data. After the Oseenlet is removed they are all exponentially small in kR(1 − cos θ) off the wake, and O(R^{−1/2}) in it.

**Result.** For fixed-support symmetric data, the truncation error is ≤ C R^{−1/2} with an explicit C. The tail over doublings is summable with ratio 2^{−1/2} ≈ 0.71; the measured ratios are 0.82 and 0.77, in the pre-asymptotic regime. No further runs are needed for the rate.

## 3. Item 3 (the R₀ = 100 run) is unnecessary — and the attempted run was invalid

- The attempted 200 → 388 shell violated the angular grid rule: the wake angle at 388 is 0.021 < the grid's 0.033 at Nt = 48. Its growth is resolution, not physics, and it is discarded.
- **Choose R₀ = 25 instead.** The interior certificate for support r ≤ 25 already exists and converges: b = 25.8 → 29.3, η(103 → 200) = 0.13, decaying.
- Everything beyond 25 goes into Lemma A:

  K_ext(25) = (2π)⁻¹ √(ν/25) · 4/(2c₁) ≈ 2.4,

  so the exterior term is ≈ 2.4·A₁(25)².
- **Budget.** The Neumann/NK closure needs η_in + 2.4·A₁(25)²·(stuff) < 1. The whole remaining quantitative question is therefore one number, A₁(25), a byproduct of C3.

## 4. B1, B2–B4 and C_rem leave the critical path

Route B certifies the periodic orbit directly by NK at Re = 50. Galdi's bifurcation theorem is not used, so its hypotheses (H1 via B1/Lemma V, H2 = B2 + B3, H3 = B4) are cross-checks, not proof steps.

The only decay facts NK needs about the mean flow are the |w| ≲ W⁻¹ bounds already built into the certificate's X-norm (D3 exterior lemma). Hence:
- **B1** (Lemma V, V1/V2, C_rem): off the critical path.
- **B2+B3 sweep, B4:** off the critical path. The Λ-fixed B4 was redone anyway: Re_c = 46.344, Ω = 0.356715, Re λ = −1.174·10⁻⁴ / +1.170·10⁻⁴ certified at 46.28 / 46.40, Re ν′ = 1.953·10⁻³. The sweep was stopped.

## 5. What is left (critical path only)

1. **Orbit on the fixed code:** `corb.py 64 48 100 46.34444 3`, running in the background. Then impose Fix(S) (a restriction, not new code logic).
2. **C3 certificate in Fix(S):** it outputs A₁(25) and the k = 0 block constant (b_in from §3, Lemma A term).
3. **Assembly (Prop. D):** check η_in + K_ext·A₁²·b_in < 1 inside the NK inequality.

D3 and D5 close with item 3 of this list; B1 is no longer required.

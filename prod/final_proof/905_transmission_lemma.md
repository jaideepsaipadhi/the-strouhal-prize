# 905 — No overlap is needed: matching ψ, ψ_r, ω, ω_r on one circle glues the two flows. First interval-certified constants

This replaces the overlap route of 902 §4 and 903 §§1–2. The thin-ring computation planned in 903 is not needed.

## 1. Transmission lemma
R = 48. Inner region 1 < r < R, outer region r > R.

**Lemma T.** Let u_i and u_e be T-periodic, divergence-free solutions of the Navier–Stokes equations in the inner and outer region, smooth up to r = R, with single-valued pressures. Suppose that on r = R, for all t:
- for angular modes m ≠ 0: ψ, ψ_r, ω and ω_r agree;
- for m = 0: ω and ω_r agree, and either the velocity u_θ agrees or the time-mean of the m = 0 part vanishes in both flows by symmetry.

Then the glued field is a solution in r > 1, and it is smooth across r = R.

*Proof.*
1. *Velocity.* For m ≠ 0, agreement of ψ and ψ_r gives agreement of u_r and u_θ. For m = 0, u_r = 0. The θ-average of the azimuthal momentum equation reads ∂_t⟨u_θ⟩ + ⟨u_rω⟩ = ν⟨ω_r⟩; the pressure drops out because it is single-valued. In ⟨u_rω⟩ only modes m ≠ 0 of u_r enter, so this term and ⟨ω_r⟩ agree on both sides. Hence ∂_t of the jump of ⟨u_θ⟩ is zero, and the jump is constant in time. It is zero by the last assumption.
2. *Velocity gradient.* Tangential derivatives of u agree. The normal derivative of u_r follows from div u = 0, that of u_θ from ω. So ∇u is continuous.
3. *Pressure.* The azimuthal momentum equation is (1/r)∂_θp = −∂_tu_θ − (u·∇u)_θ + νω_r. Every term on the right is continuous across r = R. So the jump of p does not depend on θ. It is a function of t alone and can be absorbed into p_e.
4. The stress is continuous, so the glued field is a weak solution across r = R. It is bounded with bounded gradient, so standard regularity makes it smooth. ∎

**Why this fits the solver.** Give the outer flow ψ and ω from the inner flow on r = R. The inner flow receives row A, Rψ_r + |m|ψ, and row B, a combination of ω_r and ω with an invertible coefficient of ω_r, both computed from the outer flow. ψ and ω agree by construction, so rows A and B give ψ_r and ω_r. The hypotheses hold exactly at a zero of the coupled system. No overlap, no cut-off function, no commutator.

**One thing to watch.** Row A does not see a mismatch of the form r^{−|m|}. So the ψ condition must be imposed on the outer flow by itself. The present code fits it on three circles instead. In the latest run the k = 1 traces differ by 1.0e-5 in ψ, which is 2e-7 in velocity.

## 2. The outer problem in vorticity form
With ψ and ω prescribed on r = R, the linear outer problem for the difference has ω = 0 and ψ = 0 there: a scalar Dirichlet problem for ω, and ψ from ω.

**Lemma E′.** Let k ≥ 1, div u = 0, M = sup|u| on r > R. Let ω ∈ H¹₀, ω = −Δψ with ψ = 0 on r = R, v = ∇^⊥ψ, with no circulation at infinity, and

  ikΩω + u·∇ω − νΔω = div F.

Then ‖∇ω‖ ≤ ‖F‖/ν, ‖ω‖ ≤ g‖F‖ with g = [M/ν + √(M²/ν² + 4kΩ/ν)]/(2kΩ), and ‖v‖ ≤ (2 + Mg)‖F‖/(kΩ).

*Proof.* Test with ω. The transport term is imaginary, so ν‖∇ω‖² ≤ ‖F‖‖∇ω‖. The imaginary part gives kΩ‖ω‖² ≤ M‖∇ω‖‖ω‖ + ‖F‖‖∇ω‖ ≤ (M/ν)‖F‖‖ω‖ + ‖F‖²/ν, a quadratic inequality for ‖ω‖/‖F‖. For v: ikΩω = div G with G = F + ν∇ω − uω. Since ψ = 0 on the circle, ‖v‖² = ⟨ω, ψ⟩ = −⟨G, ∇ψ⟩/(ikΩ), so ‖v‖ ≤ ‖G‖/(kΩ). ∎

At k = 1 this gives ‖ω‖ ≤ 66.3‖F‖ and ‖v‖ ≤ 178.1‖F‖ for M = 1. Uniform flow has 65.2 and 170.4, so the loss is at most 5 %. The production term is −div(vω̄). It is absorbed where 196·sup|ω̄| < 1 (M = 1.05), that is from x ≈ 800 on for the wake model of 901. This is the same place as with Lemma E.

The mean flow k = 0 still uses the Oseen spaces of 901. Its version with these boundary data has not been written.

## 3. Certified constants (`cert_constants.py`, Arb balls)
| quantity | enclosure or bound | used in |
|---|---|---|
| C = (2π)^{−1/2} | 0.398942280401 | 897 |
| constant c of Lemma S0 | [0.86457, 0.86762] | 901 |
| sup of the mean part: c·3^{−3/4} | ≤ 0.38062 < C | 902 |
| mean × mean in L^{6/5}, weight 0.54 | ≤ 0.34054 < C | 902 |
| wave × wave in L^{6/5}, weight 0.54 | 0.39753 < C | 902 |
| Lemma E, k = 1, M = 1.05: v / ∇v | ≤ 192.95 / 69.46 | 901 |
| Lemma E′, k = 1, M = 1.05: ω / v | ≤ 69.46 / 195.56 | §2 |
| weak Young constants | 3.28533, 4.66407, 2.62484 | 901 |

So **"the nonlinearity has constant at most C in the norm of 902" is now proved**, given the lemmas of 897 and 901. These are the first interval results for the Re = 50 argument. They depend on two inputs that are not certified: M ≤ 1.05 and Ω ∈ 0.38316 ± 0.00002.

## 4. Feedback T without overlap
T = 𝒜EΓ depends on where the outer flow takes over. Earlier values (902, 903) used outer data from x < 44. Here the outer solver keeps the inner flow up to x = 46.5, which leaves about 1.5 of overlap (`XN=46.5`). Its grid is flat in x, so exactly zero overlap on the circle is not possible with this code. Inputs have norm 1.

| input | gain of 𝒜 | ‖T·‖ | on U | on V | off span{U,V} | on U before |
|---|---|---|---|---|---|---|
| U | 5168 | 0.54 | **−0.53** | 0.03 | 0.10 | −0.53 |
| V (mode 2) | 974 | 0.09 | −0.08 | 0.01 | 0.04 | −0.08 |
| mode 3 of 904 | 606 | 0.36 | 0.16 | −0.01 | **0.32** | – |
| mode 4 of 904 | 452 | 0.10 | 0.06 | −0.01 | 0.08 | – |
| k = 1 blob, x = 44 | 13.8 | 1.30 | −1.28 | 0.06 | 0.20 | −0.76 |
| k = 1 blob, x = 20 | 18.1 | 0.87 | −0.86 | 0.04 | 0.13 | −1.01 |
| k = 0 blob, x = 44 | 4.6 | 0.20 | 0.19 | 0.00 | 0.07 | 0.19 |

- The feedback on U does not depend on the overlap. Only forcings that lie inside the old overlap or upstream of it change.
- The large U-parts of the two k = 1 blobs come from responses of size 14–18. In the budget a response counts with its size, so they matter far less than modes 2–4.
- The largest off-span return is now 0.32 (mode 3), not 0.15.

Leaks in the budget, from these numbers: other directions into U at most 0.012 (mode 3: 0.65 × 0.155 × 606/5168); I use 0.03. Among themselves 0.33. U into the others 0.3. 904 had guessed 0.12, 0.15 and 0.5. **The allowed Y stays at 1.9e-4** (second gain 1100; 2.05e-4 and 1.6e-4 for 978 and 1500), so the margin of 904 (about 4.6) is unchanged.

These are seven directions, not a bound over all of them.

## 5. What the proof now consists of
1. Inner approximate inverse 𝒜 on 1 < r < 48: residual of the finite matrix and the infinite remainder. **The main job.**
2. Outer solve with data (ψ, ω) on r = 48: the computed strip, then Lemma E′ (k ≥ 1) and the Oseen tail (k = 0).
3. ‖T′‖ over all directions.
4. The error Y, enclosed.
5. Lemma T, the lemmas of 897 and 901, and the budget. No large computation is left in this item.

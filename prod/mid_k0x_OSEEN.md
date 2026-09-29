# mid-k0-oseen-exterior (prefix mid_k0x_) — the k=0 exterior block with the full mean flow U0

This is pure mathematics. No computation was run, and there is no MORNING_RUNS entry: no small run is certain to close this gap.

Setting: Ω = {r > 1} (and Ω_R = {r > R}). ν = 2/Re = 0.04. U0 = e1 + w, with w → 0 at infinity and U0 = 0 on r = 1.
The steady k=0 linearisation is

  L0 v = −νΔv + (U0·∇)v + (v·∇)U0 + ∇p,  div v = 0,  v|_{r=1} = 0.

Norm (X1, k=0 block, as used in mid-coer-exterior and MID_L1H): ‖v‖_{X1} = ‖∇v‖_{L²}. The space is D0 = the closure of C^∞_{c,σ}(Ω) in ‖∇·‖, with data in D0' (dual norm ‖f‖_{−1}).

---

## A. PROVED: uniform-flow block, exact inverse norm 1/ν

**A1 (Hardy with log; D0 is a function space).** For u ∈ C_c^∞(Ω):

  ∫_Ω |u|² / (r² ln² r) dx ≤ 4 ‖∇u‖².

Proof: set t = ln r and g(t, θ) = u. Then ∫|∂_r u|² r dr = ∫|g_t|² dt and ∫|u|²/(r² ln² r) r dr = ∫ |g|²/t² dt. Apply the 1-D Hardy inequality with g(0) = 0 (constant 4) for each θ. ∎
Consequences: constants are not in D0, and D0 embeds in L²_loc(Ω̄) compactly on bounded sets (Rellich).

**A2 (existence and bound).** Let T0 v = −νΔv + ∂1 v + ∇p. For every f ∈ D0' there is v ∈ D0 with T0 v = f weakly, and ‖∇v‖ ≤ ‖f‖_{−1}/ν.
Proof (invading domains):
1. On Ω ∩ {r < ρ}, Lax–Milgram applies: the form ν⟨∇v, ∇φ⟩ + ⟨∂1 v, φ⟩ is bounded on H¹_0, and its real part is ν‖∇v‖² because ⟨∂1 v, v⟩ is imaginary (zero for real v).
2. This gives ν‖∇v_ρ‖ ≤ ‖f‖_{−1}, uniformly in ρ.
3. Take a weak limit v in D0. The terms ⟨v_ρ, ∂1 φ⟩ converge for fixed φ ∈ C_{c,σ}, by A1 and Rellich.
4. The bound passes to the limit by weak lower semicontinuity. ∎

**A3 (uniqueness).** The only D0 solution of T0 v = 0 is v = 0.
This is CITED, not rederived: Galdi, *An Introduction to the Mathematical Theory of the NS Equations* (2011), Ch. VII (2-D Oseen). D-solutions of the Oseen system in 2-D exterior domains belong to the Oseen class (v = O(r^{−1/2})), satisfy the energy equality, and vanish if the data vanish. I have not checked the exact theorem number.
Hence T0^{−1}: D0' → D0 is well defined with ‖T0^{−1}‖ ≤ 1/ν.

**A4 (sharpness, PROVED): ‖T0^{−1}‖_{D0'→D0} = 1/ν exactly (= 25 at ν = 0.04).**
Proof:
1. Take v_ε(x) = φ((x − x*)/ε) with φ ∈ C_{c,σ} fixed. Then ‖∂1 v_ε‖_{−1} ≤ ‖v_ε‖_{L²} = ε‖φ‖ = O(ε)‖∇v_ε‖.
2. So T0 v_ε = −νP Δv_ε + O(ε), in the sense of the D0' norm relative to ‖∇v_ε‖.
3. The Stokes part satisfies ‖−νPΔv‖_{−1} = ν‖∇v‖.
4. Hence ‖∇v_ε‖ / ‖T0 v_ε‖_{−1} → 1/ν. ∎
This is the steady analogue of the MID log line-81 lower bound. Any consumer must budget 1/ν for the k=0 block; it cannot be improved in this norm.

---

## B. PROVED (structure) / INDICATIVE (constant): U0 cannot be reached from e1 perturbatively, at any R, in any Oseen-scale-invariant norm pair

Write P v = (w·∇)v + (v·∇)w = div(w⊗v + v⊗w).

**B1 (D0 pair).** The natural bound is ‖P v‖_{−1} ≤ 2‖w ⊗ v‖_{L²} ≤ 4 sup(r ln r |w|) ‖∇v‖, using A1. But on the wake axis |w| ~ F/√(4πν x1) (F = deficit flux ≈ C_D ≈ 1.4), so sup r ln r |w| = ∞, even on Ω_R.
This is the same obstruction as ASM_BOUT δ_ρ ≈ 1.97 and mid-coer-exterior's r²s0 ~ 53νr. It is restated here only because it also holds on Ω_R for every R (it is not a near-body effect).

**B2 (Galdi L^q pairs are critical).** Use Galdi's 2-D Oseen estimate, f ∈ L^q (1 < q < 3/2) ⇒ ∇v ∈ L^{3q/(3−q)}. Hölder for w·∇v ∈ L^q forces w ∈ L³.
Along the Gaussian Oseen wake:

  ∫_{R<x1<R'} |w|³ = F³ (4πν)^{−3/2} √(4πν/3) ln(R'/R) + O(1).

Here the exact Gaussian integral is ∫ e^{−3x2²/(4νx1)} dx2 = √(4πνx1/3). So w ∉ L³, and the defect is logarithmic and scale-invariant: no choice of R makes the far part small.
The div-form/L^4 variant (v ∈ L⁴ via |∇E| ∈ L^t, t ∈ (3/2, 2), Young) needs w ∈ L^a with a < 3. This fails at the same endpoint.

**B3 (mechanism, PROVED at the level of the linearised wake equation).**
1. Under the parabolic scaling (x1, x2) → (λx1, √λ x2), the terms ∂1 v and −ν∂2² v are invariant.
2. The stretching term v2 ∂2 w1 has coefficient |∂2 w1| ≈ F/(√(4π) ν x1) × (Gaussian profile), which is exactly the same order.
3. Its x1-integral along the wake is F/(√(4π)ν) · ln(x1/R).
4. So a bounded cross-stream velocity v2 crossing the wake produces a log-growing streamwise response. This is the linearisation of the wake-tilt family w(x − θ x1 e2), which is O(θF/ν) and non-decaying.

This matches the measured D3-q k=0 behaviour (b grows by about +4 per doubling of R; the error is not a base-flow effect). Status: PROVED as a formal/linearised statement. The claim that it makes L0^{−1} genuinely unbounded D0' → D0 is a CONJECTURE (not proved).

**B4 (energy is also dead).**
1. Take a divergence-free bump of size ℓ ≤ √(νx1) sitting off-axis in the wake (x2 ≈ √(2νx1)), where |S12| ≈ F e^{−1/2} / (√(8π) ν x1).
2. It gives |⟨S_w v, v⟩| / ‖∇v‖² ≈ c·F, which is independent of x1, with c = O(10^{−2}–10^{−1}) (INDICATIVE).
3. Compare this with ν = 0.04: since F/ν ≈ 35, the coercivity threshold is violated at every R.

---

## C. What a correct k=0 theorem must look like (reduction, PROVED as logic)

1. **Pure Hdot¹ (D0) is the wrong target for the full U0.** A1–A4 give 1/ν for e1. B1–B4 show that neither energy nor Neumann nor any Oseen-scale-invariant L^q perturbation reaches U0, and B3 gives a concrete log-growth mechanism. So "k=0 exterior block bounded D0' → D0 with an explicit constant" is NOT provable by these routes. It may be false (conjecture B3).
2. **What remains viable (consistent with ASM F1/F2):** invert the self-similar far-field model exactly rather than perturbatively. That model is

  M v = −ν∂2² v + ∂1 v + (w_∞·∇)v + (v·∇)w_∞,

where w_∞ is the Oseen Gaussian wake. After Mellin transform in x1 it is a 1-D Hermite-type ODE in η = x2/√(νx1).
   - The data/solution norm must carry the wake-tilt direction separately: a one-dimensional "lift/tilt" mode, like the drag mode split proposed in D3_EXTERIOR.
   - With that mode removed, the conjecture is that the remaining operator is bounded in D0 ∩ (Oseen-class weight).
3. **Nondegeneracy input needed in all cases:** there is no nontrivial steady kernel of L0 at Re = 50 (the steady branch is nonsingular). This is not proved here and must come from the forward team's certified steady/mean solve.

---

## Status summary

- VERIFIED/PROVED: A1 (Hardy constant 4), A2 (existence, ‖T0^{−1}‖ ≤ 1/ν), A4 (= 1/ν exactly); B1, B2 (L³ log-divergence, exact Gaussian constant), B3 (linearised mechanism), the logic of C.
- CITED: A3 uniqueness (Galdi Ch. VII; theorem number unchecked).
- INDICATIVE: F ≈ 1.4, the B4 constant c, F/ν ≈ 35.
- CONJECTURE: L0^{−1} is unbounded D0' → D0 (log, wake tilt); boundedness holds after a one-mode tilt split in an Oseen-class norm.
- NOT DONE: the bounded inverse with the full U0. The item's goal is not reached. It is reduced to (i) the self-similar wake ODE spectrum, (ii) the tilt-mode split, and (iii) nondegeneracy.

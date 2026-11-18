# 391 — Scoping a Hopf-anchored proof at Re = 50: CLOSED NEGATIVE (the amplitude is not small in operator norm)

Status: 2026-11-18. Scoping, self-refereed (§4). All numbers are order-of-magnitude.

## 1. The route
Blow up around the Hopf point: u = U_s(Re) + ε(Aφe^{iωt} + c.c.) + ε²w, with (w, Ω, Re) solved as functions of ε. The linear operator to invert is
the linearisation about the **steady** flow, which is time-independent, so it is **block-diagonal in k exactly**: J_k = ikω + L_s on the complement of the critical
modes ±φ. All harmonic coupling enters as ε·N_φ. The payoff would be: certify each J_k separately (certinv2 as it is, b = 1, no coupled core), then close by a
Neumann series in ε. That needs

  θ := ε‖N_φ‖ · sup_k ‖J_k⁻¹ (complement)‖ < ½.

## 2. Size at Re = 50
- ε‖N_φ‖: the street velocity amplitude ≈ 0.35, times a derivative factor ≈ 5 (as in 389/390a), gives ≈ 1–2.
- ‖J_k⁻¹‖ on the complement: the steady wake is strongly non-normal (convective). Resolvent gains at k = 0, 2 are O(10²) (global-mode/resolvent
  analyses of the steady cylinder wake near onset; IND).
- So θ ≈ 10²: **≫ ½.** The ledger has the same verdict with numbers (Round 6, Sept 25): about the **mean** flow, which already absorbs the O(ε²)
  distortion and is the better anchor, the block-diagonal Neumann gives θ ≈ ‖L_k⁻¹‖·|ω₁| ≈ 40–100 at Re = 50.

## 3. How close to onset would it work?
θ ∝ ε ∝ √(Re − Re_c). Bringing θ from ~50 to ½ needs ε smaller by ~10², i.e. Re − Re_c smaller by ~10⁴: **Re ≈ Re_c + 4e-4.** That is far below the
prize's Re ≥ 50. A partly coupled variant (couple k ∈ {0, ±1, ±2}, Neumann above) runs into the same ratio at every k until the resolvent's 1/(kΩ) decay wins,
around k ≈ 40–100. That is exactly the coupled band of the present architecture (388/389). **No gain.**

Reason in one line: Re = 50 is near onset in the *eigenvalue* sense (σ_r small), but **not in the operator-norm sense**. The non-normal resolvent gain
multiplies the amplitude, and that product is O(10–100), not small.

## 4. Self-referee
- The block-diagonal structure of J_k about U_s is exact. ✓ The Neumann condition is the correct sufficient criterion. ✓
- The resolvent-gain magnitude is the weak input (IND). But the independent ledger measurement (θ 40–100 about the mean flow, FD orbit, Round 6) gives the
  same conclusion with margin ×100. Even ×10 errors do not reopen the route.
- Not covered: Hopf-type existence arguments that never invert the full linearisation (e.g. topological degree in a centre-manifold reduction). Those still need
  a certified centre-manifold remainder of the same coupled size, which is no cheaper.
- Verdict: **ACCEPT (negative).**

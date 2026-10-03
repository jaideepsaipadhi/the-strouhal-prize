# 339 — Sign of k=2 generation from k=±1 products

## 1. Analytic sign (first principles; exact)
The street equations in similarity variables are in divergence form. The cross-stream flux term is −∂_η(v ω). Its Hermite projection on mode m gives T_{m;ab} = −∫ψ_m′ψ_aψ_b, with ψ_m(η/√2) and profile e^{−η²/4} (328 basis).

Since ψ₁ψ₀² → 0 at ±∞, we have ∫(ψ₁ψ₀²)′ = 0. That gives
  ∫ψ₁′ψ₀² = −2∫ψ₀′ψ₀ψ₁, i.e. **T_{1;00} = −2 T_{0;01}**, identically.

This is integration by parts only. No Hermite detail enters, apart from ψ decaying.

arb (acb.integral) gives:
- T_{1;00} = −0.578216713722720
- T_{0;01} = 0.289108356861360
- ratio = −2.0000000000000 ± 4e-14

So under any closure where one transport constant multiplies both the k=1←(1,0) flux and the k=2←(1,1) flux, the sign is **−2 (the Galerkin value)**. 325's +1 comes from the per-class rescaling: it divides each class by its own reference triple, which discards the sign of the parity flip. That makes the +1 an artefact of the rescaling, not a modelling freedom. The 312 β are magnitudes, so they carry no information against this.

Proviso (MODEL): the identity assumes v_k is produced from ω by the same η-kernel for k=1 and k=2. The k-dependence of the Biot–Savart kernel (λ_k) changes the magnitude. It can only change the sign if β_{11}/β_{10} < 0, and with majorant-built β that never happens.

## 2. Data check: a339/sign339.py
For r in [RMIN, R] on the wake arc, the script computes:
- Hermite coefficients c_{k,m} of ω_k;
- the true k=2 forcing N₂ = −u₁·∇ω₁, projected on ψ₁;
- the time-shift invariants ρ = c_{2,1}/c_{1,0}² and g = F_{2,1}/c_{1,0}².

Plumbing test on /tmp/claude-0/sd (the local test orbits):
- **Parity is exact.** c_{1,1}/c_{1,0} and c_{2,0}/c_{2,1} are about 1e-17: ω₁ is even and ω₂ is odd, as the street symmetry requires.
- **The local orbits do not settle the sign.** On r300, arg ρ = −0.52π / +0.30π / +0.97π at r = 250 / 275 / 300, so it is not phase-locked in r. On these orbits |c_{1,0}| on the η ≤ 8 arc is about 1e-5, so they are not the converged trace242 orbit.

Pod command (converged R300 orbit):
```
cd scripts && GAL_R=300 OMP_NUM_THREADS=1 python3 a339/sign339.py $ORBIT_NPZ 250 8
```
How to read the output:
- If sign(Re g) is −1, stable across r = 250–300, with arg g near π, this confirms the Galerkin −2 (relative to k=1 transport, whose T_{0;01} > 0).
- If it is +1, that supports 325.
- If arg ρ drifts in r, k=2 is not slaved, and neither closure's real coefficient applies.

Status: analytic sign settled (−2, exact identity). Data confirmation pending the pod run. All float output is IND.

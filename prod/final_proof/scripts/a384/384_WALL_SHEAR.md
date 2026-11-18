# 384 — Can the wall shear be removed from the tail threshold k₀? (No: two obstructions)

Status: 2026-11-18. Self-refereed (§5). Target: Lemma T of 04 (sectorial tail lemma),

  k₀Ω > G + C_U√(s/ν),   G = sup‖∇U‖, s = sup(−λ_min sym∇U), C_U = sup|U|,

which sets where the certified per-harmonic band ends.

## 0. Why it matters
Without the wall, the constants are C_U ≈ 1.5, G ≈ 2.5, s ≈ 1, which give k₀ ≈ 25 (04). The wall shear G_W ≈ 10–12 (ledger v60) gives G ≈ 11 and
s ≈ G_W/2 ≈ 5.5 (pure shear has eigenvalues ±G_W/2). Then 11 + 1.5·√(5.5/0.0308) = 11 + 20.0 = 31.0, and with Ω = 0.44, **k₀ ≈ 71**.
So the wall alone costs ≈ 45 certified harmonics, ≈ 120–200 pod-hours at 2.7–4.5 h each. That is the prize target for 384.

## 1. Proposition 1 (Hardy localisation at a no-slip wall is scale-invariant: no gain)

The only component of ∇U that carries G_W at the wall is S_nt = ½∂_nU_t (because U = 0 on the wall forces ∂_tU = 0 there and
∂_nU_n = −∂_tU_t = 0). Its contribution to both pairings carries a factor u_n, and for solenoidal u with u = 0 on the wall,
u_n = −∫₀^d ∂_t u_t, so Hardy gives ‖u_n/d‖ ≤ 2‖∂_t u_t‖. Hence

  |⟨u, S u⟩_wall| ≤ 2M‖∇u‖‖u‖,  |⟨u·∇U, Hu⟩_wall| ≤ 2M‖∇u‖‖u‖,  M := sup d·|∂_nU_t|.   [PROVED, modulo curvature terms O(d)]

The price is an extra ‖∇u‖, which can only be paid through ν‖∇u‖² (step 1 of 04). Absorbing it costs ≈ M²/ν. Now in a
boundary layer of thickness δ, the profile ∂_nU_t ≈ G_W φ(d/δ) gives M = c_φ G_W δ (c_φ = sup xφ(x)), and the momentum balance fixes
δ ≈ c_δ√(ν/G_W). Therefore

  M²/ν ≈ c_φ²c_δ² · G_W.

**The Hardy bound returns G_W multiplied by a profile constant.** It is scale-invariant: the wall shear is a viscous-scale feature, so
localising it costs exactly 1/ν, which cancels the gain δ². Numbers: inserting the trade into step 1 gives ‖∇u‖ ≤ 2Mx/ν + …, and with
M ≈ 0.5 (IND) the threshold rises (2M/ν ≈ 32, times C_U + 2M ≈ 2.5, gives ≈ 80, against 31). Inserting it into step 2 only (keeping crude s)
gives k₀Ω > G_r + (C_U + 2M)√(s/ν) ≈ 2.5 + 2.5·13.4 = 36 (k₀ ≈ 82), also worse. **Conclusion: no Hardy-type wall
localisation improves Lemma T at this Re.** ∎ (The scaling statement is exact for self-similar layers; the profile constant is IND.)

## 2. Proposition 2 (time-oscillation cancellation cannot help)

The wall shear splits as G_W = G₀ (mean) + G_osc (harmonics j ≠ 0). In the Hilbert pairing, the mean part
⟨u·∇U₀, Hu⟩ involves a time-independent multiplier that commutes with H, so there is no oscillatory cancellation; only G_osc
could cancel. But the friction-drag component of C_D is steady: the wall shear is dominated by G₀ (oscillating wall shear ≈ 10–25 % of the mean
at Re 50–100, IND, from the lift/drag oscillation amplitudes ΔC_D ≪ C_D). So cancellation affects at most ≈ 0.1–0.25 G_W, i.e.
k₀ 71 → ≈ 66–69. **Not worth a lemma.** ∎

## 3. Does Re = 50 help? Barely.
G_W ∝ √Re (laminar boundary layer) gives G_W(50) ≈ 9.6. With ν = 0.04: s ≈ 4.8, √(s/ν) ≈ 11, so the threshold is 9.6 + 1.4·11 ≈ 25; with Ω ≈ 0.38,
k₀ ≈ 66. Lemma T is insensitive to Re in [50, 65]. (Re = 50 helps elsewhere: harmonic decay ≈ 0.12 against 0.43, so x̄ needs ≈ 10
harmonics instead of ≈ 25. But that is the cheap stage, 382/383.)

## 4. Bottom line of 382–384
1. The orbit degree K_s ≈ 20 cannot be lowered by norm design (383, Prop A/B).
2. The per-harmonic certified band ≈ 66–71 cannot be lowered by energy tricks at the wall (384, Prop 1/2). It is a
   viscous-scale feature, and Lemma T is sharp up to profile constants.
3. Remaining levers act on the **cost per certified harmonic** (≈ n²·b), not on the number of harmonics:
   - (a) b = 1 above the coupled core (per-harmonic blocks, which is already the plan, ledger l.377);
   - (b) n per harmonic: for large k, the exterior r > R_k is handled by the Oseen-periodic resolvent (‖∇R_k‖ ≈ 1/(νkΩ))
     plus a small perturbation sup_{r>R_k}|U − e₁|/(νkΩ). At k = 30 this needs |U − e₁| ≲ 0.2 → R_k ≈ 100 (wake deficit ≈ 2.1/√r).
     That is a modest gain, ×(100/300)² ≈ 1/9 in n² for k ≳ 30 (IND). **This is the one live lever (candidate 385).**

## 5. Self-referee
- Prop 1: the Hardy step is standard (the 1-D Hardy inequality in d, with u_t(0) = 0). The scale-invariance argument uses the
  boundary-layer scaling δ ∝ √(ν/G_W). That holds for the attached layer; near separation (θ ≈ 115–125°) G_W → 0, so that region does
  not bind. The claim is "no improvement of Lemma T's sup-structure", not "no improvement possible": an anisotropic,
  wall-adapted weight in the energy itself (not attempted) is outside this proposition.
- Prop 2: relies on G_osc ≪ G₀, which is IND (FreeFEM/orbit wall-shear harmonics would settle it).
- §3, §4(b): IND estimates.
- Verdict: **ACCEPT as negative (Prop 1 PROVED in form, constants IND).** One live lever remains: §4(b).

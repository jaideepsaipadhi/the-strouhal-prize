# ASM_OM0H2: explicit Hölder constant for the e-row, ω₀ = ∇Φ*G (item asm-om0-holder2)
Status: pure math, no runs. Closes ASM_NORM_RB §5(iv) ("the e-row C^α constant is MISSING"), conditional on hypothesis (W3) below.

## Setup and hypotheses
Φ = (1/2π)log|x|. ω₀(z) = ∫_D ∇Φ(z−y)·G(y) dy for z ∈ R², with G := 0 inside the disk r<1.
Data: M := sup_D Ŵ²|G| (the Y0 row), S := sup_D Ŵ|ω₀| (the sup part of e, the "sup row").
Kernel: |∇Φ(z)| = 1/(2π|z|), |∇²Φ(z)| ≤ 1/(π|z|²). The bound |∇³Φ| is NOT needed; the far field is handled by harmonicity instead.
Weight (ASM_NORM_RB, ASM_WNORM, h = 1):
 (W1) Ŵ ≥ 1.
 (W2) Ŵ² ≤ (1+r)(1+h) = 2(1+r).
 (W3) Ŵ(x) ≤ e^{a|x−y|} Ŵ(y) along straight segments, with a = 1.5. This follows from |∇log Ŵ| ≤ ½(1/(1+r)+2) ≤ 1.5 PROVIDED that formula holds on all of R², including inside the disk. ASSUMPTION TO CHECK against ASM_WNORM. If it holds only for r ≥ 1, use a path around the disk with factor π/2, i.e. a = 1.25·π/2 = 1.97, and redo the numbers below.
Hölder pairs: x, x' ∈ D with δ := |x−x'| ≤ 1.

## Theorem
For δ < 1/4:
  |Ŵω₀(x) − Ŵω₀(x')| ≤ δ { M[4e^{2aδ} + 4e^{a} + 8e^{a} log(1/(2δ))] + S[4e^{3a/4} + a e^{aδ}] }
                    ≤ δ { M(26.4 + 35.9 log(1/(2δ))) + 14.5 S }     (a = 1.5).
For 1/4 ≤ δ ≤ 1: |Ŵω₀(x) − Ŵω₀(x')| ≤ 2S trivially.
Hence, for every 0 < α < 1:
  [Ŵω₀]_α ≤ C_M(α)·M + C_S(α)·S, with
  C_M(α) = 26.4·4^{α−1} + 35.9·2^{α−1}/(e(1−α)),  C_S(α) = max(14.5·4^{α−1}, 2·4^α).
  α = 1/2: C_M ≤ 31.9, C_S ≤ 7.25.   α = 1/4: C_M ≤ 19.8, C_S ≤ 5.13.
  (C_M blows up like 1/(1−α) as α → 1. That is the log-Lipschitz obstruction, and it is expected.)

## Proof
Fix x. Take d = 1 (the frozen ball) and δ < 1/4.
0. Weight split: Ŵω₀(x) − Ŵω₀(x') = Ŵ(x)[ω₀(x)−ω₀(x')] + [Ŵ(x)−Ŵ(x')]ω₀(x'). By (W3), the second term is ≤ (e^{aδ}−1)S ≤ aδe^{aδ}S.
   Frozen-ball ratio: for y ∈ D, Ŵ(x)|G(y)| ≤ M Ŵ(x)/Ŵ(y)² ≤ M e^{a|x−y|}/Ŵ(y) ≤ M e^{a|x−y|} by (W3) and (W1). One factor only, so on B(x,d) the cost is e^{ad}, not e^{2ad}.
1. Split ω₀ = ω_n + ω_f, where ω_n(z) = ∫_{D∩B(x,1)} ∇Φ(z−y)G(y)dy.
2. Region I, |x−y| < 2δ: ∫_{B(x,2δ)} |∇Φ(x−y)| + |∇Φ(x'−y)| dy ≤ (1/2π)(2π·2δ + 2π·2δ) = 4δ. Here ∫_{B(c,ρ)}|z−y|^{-1}dy is largest at z = c and equals 2πρ. The weight contributes e^{2aδ}. Contribution: 4δe^{2aδ}M.
3. Region II, 2δ ≤ |x−y| < 1: every z on [x,x'] has |z−y| ≥ |x−y|/2, so |∇Φ(x−y)−∇Φ(x'−y)| ≤ 4δ/(π|x−y|²). Integrating gives 8δ log(1/(2δ)), and the weight contributes e^{a}. Contribution: 8e^{a}δ log(1/(2δ))M.
4. Far field (goes to the sup row): ω_f is harmonic on B(x,1), because every source y there has |x−y| ≥ 1. For z ∈ [x,x'] we have B(z,1/2) ⊂ B(x,3/4). The 2D interior gradient estimate |∇u(z)| ≤ (2/ρ)sup_{B(z,ρ)}|u| gives
   |ω_f(x)−ω_f(x')| ≤ 4δ sup_{B(x,3/4)} (|ω₀| + |ω_n|).
   - At z ∈ D: Ŵ(x)|ω₀(z)| ≤ S Ŵ(x)/Ŵ(z) ≤ e^{3a/4}S.
   - At z in the disk: ω₀ is harmonic there (G = 0) and continuous up to r = 1, so by the maximum principle |ω₀(z)| ≤ max_{r=1}|ω₀| ≤ S (using W1). Also Ŵ(x) ≤ √(2·2.75) = 2.35 ≤ e^{3a/4} by (W2), since |x| ≤ 1.75. Same bound.
   - Ŵ(x)|ω_n(z)| ≤ Me^{a}·(1/2π)·2π·1 = e^{a}M.
   Contribution: δ(4e^{3a/4}S + 4e^{a}M).
Summing 0–4 gives the theorem. Numbers: e^{0.75} = 2.117, e^{1.5} = 4.482, e^{1.125} = 3.080, a·e^{aδ} ≤ 1.5·1.455 = 2.18. The Hölder sup uses max_{t} t^{β}log(1/(2t)) = 2^{−β}/(eβ) with β = 1−α, attained at t = ½e^{−1/β} < 1/4.

## Verified vs. assumed
VERIFIED by hand, with every step elementary: the region split, the one-factor frozen-ball ratio, the harmonic far field, the maximum principle for disk points, and the arithmetic.
ASSUMED: (W3) with a = 1.5 on R² (see above). Also, S is taken over D, and ω₀ continuous up to r = 1 follows from the log-Lipschitz regularity.
Consequence for the ledger (stated, not entered): e ≤ (1 + θ_H C_S)·S + θ_H C_M·M, so the Hölder part of e costs only sup-row and Y0 quantities.

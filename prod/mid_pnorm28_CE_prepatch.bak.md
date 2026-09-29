# mid_pnorm_CE — how ‖p‖_P combines ψ and ω, and the final ĉ_E (item mid-vtrace-Pnorm)

## 1. Which norm P uses [VERIFIED from source]
- ASM_THEOREM §8.2 defines only the graph norm ‖x‖_X = ‖x‖_{X₀} + ‖𝓛₀ω‖_Y + |Ω| + |D|. All pieces are ADDED, and it does not choose between sum and max for the P block.
- The P-block convention is fixed in MID_NTP §1 (ratified, ACCEPTED_WITH_CAVEATS, MIDDLE_LOG l.1180):
  ‖p‖_P = ‖ψ_p‖_{ℓ¹_ρ} + ‖ω_p‖_{ℓ¹_ρ}  (SUM norm).
- ASM_SCHUR §5.1 (l.130-135) advises the sum norm on X₀ = X_P ⊕ X_Q, because a max-norm costs κ_N = 2.
- This is consistent with §8.2's additive structure, so P is a SUM norm.

## 2. Lemma (exact combination) [PROVED]
Fix a harmonic k in the band k₀−K ≤ |k| < k₀. Theorem V gives
  ‖∇ψ_{p,k}‖_{L²(E)} ≤ a_k‖ψ_p‖_{ℓ¹_ρ} + b_k‖ω_p‖_{ℓ¹_ρ},
with a_k = C_E ρ_t^{−|k|} and b_k = C_ω(k) ρ_t^{−|k|}. Here ‖ω_{p,k}‖ ≤ ρ_t^{−|k|}‖ω_p‖_{ℓ¹_ρ}, which is the same bookkeeping as Thm C/X.
- In the sum norm: a‖ψ‖ + b‖ω‖ ≤ max(a,b)(‖ψ‖+‖ω‖) = max(a,b)‖p‖_P. This is SHARP: put all the mass in the block with the larger coefficient.
- In a max norm, the sharp constant would be a+b. The value "2·max" is never the sharp constant in either norm. It is only an upper bound for a+b.
- Uniformity over the band: ρ_t ≥ 1, and C_ω(k) is nonincreasing in |k| (Lemma M, MIDDLE_LOG l.1437). Therefore
  sup_k max(a_k,b_k) = ρ_t^{−(k₀−K)} max(C_E, C_ω(k₀−K)).

## 3. Final constant [PROVED, given Thm V / Lemma M and the 2A_u^E prefactor of Thm C/X]
  **ĉ_E = 2 A_u^E ρ_t^{−(k₀−K)} · max(C_E, C_ω(k₀−K))**   (P in the sum norm, as ratified).
- The form in mid_vtrace_TRACE Thm V, 2A_u^E ρ_t^{−(k₀−K)}(C_E + C_ω), is VALID but loose. It is the correct form only if P were a max norm.
- The factor 2 in 2A_u^E is the pre-existing Thm C prefactor. It is NOT a sum/max factor and is unchanged.

## 4. Numbers (k₀−K = 30, ρ = 1)
| (R,M) | C_E | C_ω(30) | max (adopted) | C_E+C_ω (old) |
|---|---|---|---|---|
| (100,30) | 20.0 | 7.0517 | 20.0 | 27.05 |
| (25,24) | 16.4 | 3.5526 | 16.4 | 19.95 |

- C_ω is an interval upper bound (mid_vtmono_interval.py).
- C_E is floating (reproduced by the referee). It is not interval-certified, so it is ESTIMATED as a number, although its formula is proved.
- So C_E dominates, and the ω part costs NOTHING in ĉ_E at these parameters. If k₀−K < 30, recheck, because C_ω grows as |k| falls (1.4e4 at |k|=1).

## 5. Remains
- Interval-certify C_E. It is a closed form, so this is a trivial run. No MORNING_RUNS entry is proposed.
- (H_ω) and the B-side mirror bound are unchanged (mid-vort-trace caveats).

# FWTHR — far-wake high-angular-mode threshold (item farwake-threshold, prefix fwthr_)

**Goal.** Replace the unbounded angular threshold M*(r) from TAIL_CONSTANTS §3 with an estimate of energy type.

**Method.** Purely mathematical. The only numbers used are the TAIL §3 table, rescaled by hand. No scripts. No MORNING_RUNS entry.

**Labels.**
- **[R]** = rigorous: proved here, under the stated hypotheses.
- **[I]** = indicative: uses FD-grid sups, which are not enclosures.

**Setup.**
- Exterior domain D = {r > 1}, with ν = 0.04.
- High angular projector P_M keeps the angular Fourier modes |m| ≥ M.
- v = ∇^⊥ψ is the perturbation velocity, div v = 0, v = 0 on r = 1, and ω = curl v.
- The stretching term is s(v) = v·∇ω̄.

## 1. Why the pointwise criterion must grow [R]
- TAIL §3 requires ν(m/r)³ > |∇ω̄|.
- With |∇ω̄| ≍ r^{-3/2} along the wake (D3_EXTERIOR), this forces M*(r) ≍ r^{1/2}/ν^{1/3}.
- **Conclusion:** no weight r^α can remove the growth if the absorbing term is only the angular dissipation ν‖∂_θω/r‖².
- Reason: the dissipation carries the weight r^{-2}, and the stretching carries |∇ω̄|·|v| with |v| ~ (r/M)|ω| on mode M. So the ratio of stretching to dissipation is r³|∇ω̄|/(νM³), whatever weight is used.
- Therefore (a) holds only on a bounded region. The far field needs a second ingredient, option (b).

## 2. Lemmas

**H1 (angular Hardy inequality) [R].**
- If f ∈ H¹(D) has only angular modes |m| ≥ M' ≥ 1, then ‖f/r^β‖ ≤ ‖r^{1−β}∇f‖ / M' for every β.
- Proof: |∂_θ f|/r ≤ |∇f|, and Parseval in θ gives ∫|∂_θ f|² ≥ M'² ∫|f|² on each circle.
- The Cartesian components of a P_M field carry modes |m| ≥ M−1, so we take M' = M−1.

**H2 (weighted curl identity) [R].**
- For div v = 0 with v|_{r=1} = 0, the pointwise identity is |∇v|² − ω² = ∂_i(v_j∂_j v_i).
- Take the weight φ = r^{-2}, so |∇φ| = 2r^{-3}. Then ‖∇v/r‖² ≤ ‖ω/r‖² + 2‖v/r²‖‖∇v/r‖.
- H1 with β = 2 gives ‖v/r²‖ ≤ ‖∇v/r‖/(M−1).
- Hence, for M ≥ 4:
  - ‖∇v/r‖ ≤ c_M‖ω/r‖, with c_M = (1 − 2/(M−1))^{-1/2};
  - ‖v/r²‖ ≤ c_M‖ω/r‖/(M−1).

**H3 (unweighted) [R].** ‖v/r‖ ≤ ‖∇v‖/(M−1) = ‖ω‖/(M−1). This uses ‖∇v‖ = ‖ω‖ for v ∈ H¹₀, div v = 0.

## 3. Radially weighted criterion, option (a) [R as an implication]

Split the stretching term at r = R0.

**Inner part.**
- |∫_{r<R0} s(v)ω| ≤ T(R0)·‖v/r²‖·‖ω/r‖, where T(R0) = sup_{t, r<R0} r³|∇ω̄|.
- By H2 this is ≤ T(R0)·c_M/(M−1)·‖ω/r‖².
- The angular dissipation satisfies ν‖∇ω‖² ≥ νM²‖ω/r‖².

**Criterion.** The inner stretching is absorbed by a fraction θ of the angular dissipation if

  θ ν M²(M−1) ≥ c_M T(R0).  (★)

In terms of the TAIL table: r³|∇ω̄| = ν M*(r)³, so T(R0) = ν·max_{r≤R0} M*(r)³.

**Outer part.**
- |∫_{r>R0} s(v)ω| ≤ A(R0)·‖v/r‖·‖ω‖_{r>R0} ≤ (A(R0)/(M−1))·‖ω‖², where A(R0) = sup_{t, r>R0} r|∇ω̄|.
- A is bounded because r·r^{-3/2} → 0. This is a bounded L² perturbation, but it is not dominated by the dissipation. See §4.

**Numbers [I] (TAIL §3 grid sups; θ = 1).**

| R0 | T(R0) = ν max M*³ | smallest M satisfying (★) | c_M |
|---|---|---|---|
| 3 | 31.1 (wall and r = 3 comparable) | **M* = 10** (900 ≥ 1.134·778 = 882, only just); **11** with margin | 1.13 |
| 5 | 72.6 | 13 | 1.09 |
| 9.6 | 403 | 23 | 1.05 |
| 31 | 4.7e3 | 50 | 1.02 |
| 100 | 1.72e4 | 76 | 1.01 |

- With θ = 1/2 (keeping half the dissipation), R0 = 3 needs M = 13.
- A(R0) ≈ max_{r≥R0} ν M*(r)³/r²: 3.3 at R0 = 3 (r = 3), 4.9 at r = 31, 1.7 at r = 100. So A(3) ≈ 5 [I], and the outer term is ≤ 5/(M−1)·‖ω‖², about 0.5 at M = 11 [I].

## 4. The far field r > R0, option (b) [partly R, the key step open]

**Rigorous parts [R].**
- For r > R0, write ū = e₁ + w̄. The perturbation operator is the Oseen operator plus the terms w̄·∇ and s(·).
- In the D3_EXTERIOR wake-weighted norm (weight W), s(v) is a decaying source. D3 lines 63–67 give |v||∇ω̄| ≲ r^{-2} in the wake and exponentially small outside it. It is treated for all angular modes at once, with no mode threshold.
- The outer stretching term is a bounded operator in L² on each P_M, with norm ≤ A(R0)/(M−1) by H3. So the high modes are uniformly subordinate in the outer region.

**Open.**
- The Oseen exterior operator has no L² spectral gap at low time frequency.
- The claim that "the Oseen/DtN part handles all modes on r > R0" therefore rests on the D3 exterior resolvent bound in the W norm.
- D3 itself reports that the shell errors do not decay with R (D3 lines 125–135). **So (b) is conditional on D3-q / the fix in D3 §(135).**

**Also open.**
- The sign of the DtN boundary term at r = R0 on the P_M modes.
- It is dissipative (≈ −|m|/R0) for the pure Laplace/Stokes DtN. For the Oseen DtN at Re_R0 = R0/ν = 75 this is plausible but **not proved** here.
- Where the time frequency is high (k ≥ k0 ≈ 60, TAIL §2), the outer L² term is absorbed by the Lemma 1 gap k0Ω − Y0 ≈ 3.4 [I], since A/(M−1) ≈ 0.5 < 3.4. **This part closes** [R as an implication, I in its numbers].

## 5. Conclusion
- **Proposed split:** R0 = 3 with M* = 11 (θ = 1), or M* = 13 (θ = 1/2), via (★).
  - This is a rigorous implication from T(3). T(3) = 31.1 is [I] and needs an enclosure of sup r³|∇ω̄| on 1 ≤ r ≤ 3.
- **On r > 3:**
  - For time harmonics k ≥ k0, the outer part closes by H3 plus Lemma 1 (outer term ≤ A/(M−1)·‖ω‖², with A ≈ 5 [I]).
  - For the band harmonics k < k0, the outer part must come from the D3 exterior (Oseen) bound, which is still open.
- **If a larger inner region is wanted:** M* ≈ 23 at R0 ≈ 10, following M* ~ 1.2·R0^{1/2}/ν^{1/3}.
- **What (a) cannot give:** a uniform M* on the whole exterior. §1 proves this is structural, not an artifact of the estimate.

**Remaining gaps.**
1. Enclosures of T(3) and A(3). These need the spectral orbit plus a derivative enclosure (FF_CONSTANTS §5); they are not a small computation.
2. The sign of the Oseen DtN on the high modes.
3. The D3 exterior bound at low time frequency.

**MORNING_RUNS.** No entry. No small computation is certain to close any of these gaps.

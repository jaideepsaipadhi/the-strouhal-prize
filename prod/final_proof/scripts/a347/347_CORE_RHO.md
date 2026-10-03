# 347 — Core residual ρ_h,0: amplification, definition, measurement

2026-10-02. Binder 3 of ASSEMBLY_V82 (core transparency loop). Inputs: 306 §3–4, 309, 313, 326 §3–4.
Scripts: `cs2_347.py` → `cs2_347.log` (arb), `na347.py` → `na347_r300_plumbing.log`, `rho347.py` → `rho347_r300_plumbing.log`.
No other file edited. Labels: PROVED / arb / IND (coarse) / OPEN.

## 0. Verdict

1. **c_S₂ = 12 is under-booked.** 306's commutator formula uses one Poincaré factor. With Y_c = V(D₂)′ normed by ‖∇φ‖, and N_A measuring ‖∇u‖ only (na326 Gram K = ∇u), the zero-order terms (Ū·∇χ)u and νΔχ·u need ‖u‖_{L²(S₂)} as well as ‖φ‖_{L²(S₂)}, so two factors are needed. Consistent booking (arb, S₂ = [20,30], U = 1.2) gives **c_S₂ = 97.8** (Lipschitz cut, viscous term integrated by parts) and **183** (quintic). The product is then 1.1·10⁵, not 1.38·10⁴.
2. **Sharp Poincaré does not help.** The exact radial constant is P\* = 28.1105 (arb, a Bessel secular equation), against P₂ = 28.397. That is a 1 % gain.
3. **The cure is localization: replace c_S₂·N_A by one composite gain [IND, coarse].**
   - Definition: G_S₂ := sup (a₁‖∇u‖_{S₂} + a₀‖u‖_{S₂}) / ‖ρ‖_N with u = J₀⁻¹ρ on Fix(S).
   - Coefficients: a₁ = (ν + 1)gP\*, a₀ = (U + ν/P\*)gP\*, g = 1/10.
   - Coarse r300 (12,6,24,2) values:
     - N_grad,S₂ = 2.21·10², against N_A = 1.15·10³;
     - N_0,S₂ = 3.92·10³, against P\*N_A = 3.24·10⁴;
     - **G_S₂ ≤ √2·σ = 1.88·10⁴**.
   - **Honest requirement: ‖ρ_h,0‖_N ≤ 0.05/1.9·10⁴ ≈ 2.7·10⁻⁶** (in place of 3.6·10⁻⁶).
   - Caveat: the pressure term is booked as g·P\*·‖∇u‖_{S₂}, the 326 convention ‖p‖ ≲ ‖∇u‖. That is not proved for L_w. A pressure Gram on S₂ is owed.
4. **The structure of ρ_h does not give a sharper product at k = 0 beyond item 3.**
   - The edge pieces enter only through the N-norm of a layer at r = R. Their propagation R → S₂ would add a further (30/300)^{|m|−1} factor for the potential part. That factor is not proved for L_w, and the edge pieces do not need it (§3).
   - The binding piece is the band edge r_tr,0 / out-of-space r_int, and these are resolution quantities.

## 1. c_S₂ (arb, `cs2_347.log`)

Commutator: [L,χ]u = (Ū·∇χ)u − 2ν∇χ·∇u − ν(Δχ)u + p∇χ. Integrating the viscous part by parts gives
−ν⟨∇χ·∇u, φ⟩ + ν⟨u, ∇χ·∇φ⟩. So any Lipschitz χ works, with g = ‖∇χ‖∞ = 1/ℓ.

| S₂ | P₂ (306) | P\* (sharp) | 326-booking quintic | consistent quintic | **consistent Lipschitz** |
|---|---|---|---|---|---|
| [20,25] | 18.722 | 18.612 | 15.5 | 163 | 87.1 |
| [20,30] | 28.397 | 28.111 | 11.7 | 183 | **97.8** |
| [20,40] | 45.299 | 44.601 | 9.2 | 228 | 122 |

The U·g·P\*² term is 98 % of the consistent value. Widening S₂ does not help, because P\*²/ℓ grows. Hence §0.3: measure ‖u‖_{L²(S₂)} directly instead of through Poincaré.

## 2. Definition of ‖ρ_h,0‖_N (what rho347 measures)

The class is N = {div G + F·δ\*}, with ‖ρ‖_N = inf‖G‖_{L²(R²)} + |F| (306 §4). ρ_h,0 is the k = 0 total residual of the transparently continued core solution. On Fix(S) at k = 0 there is no m = 0 column. It splits into:

- **(I) r_int,h**, the in-space interior rows: (Σ_m β_m\* W_m⁻¹ β_m)^{1/2}, where W_m is the Gram of ∇(Aφ_j) on D₂ (Neumann, so the test fields are not zero at R). This is a lower bound for r_int. The out-of-space part is **Z₁^c**, which needs certinv2 and cannot be read from the residual.
- **(B) row B**, with δ = R(ω_r − X₀ω) against the arb X₀ table. Lemma 326-N gives √πνR(Σ|δ_m|²/m²)^{1/2} + 2πνR(|δ₁| + |δ₋₁|).
- **(A) row A**, with jump j_m = a_m/R in u_θ. A C¹ collar ψ_c = j·δs(1−s)² repairs it. Then ‖ρ_A‖_N ≤ Σ_m (ν‖∇u_c‖ + U‖u_c‖), minimised over δ. [IND constant, numeric quadrature]
- **(T) the table radius**, √πνR·R‖Xrad‖₂‖ω₀‖·(1 + 2√(2π)).
- **(E) the band edge**, √πνR·S₀/(M + 1) with S₀ = RΣc(m′)|ω₀,m′| (326 §3).

**Usage:** `python3 rho347.py ORBIT.npz --k0tab=<arb X0 npz> --oob=<313 oob npz | sym326 npz> [--U --json]`. The convention is read from meta, and the script refuses an env mismatch.

## 3. Newton residual → ‖ρ‖_N (conversion constants)

For the in-space part: ‖ρ_in‖_N ≤ C_int|R_int|₂ + C_B|R_B|₂ + C_A|R_A|₂.
- C_B = √πνR + 2√2πνR = **98.4** (PROVED, Lemma 326-N, R = 300).
- C_int = max_m λ_min(W_m)^{−1/2} = **90.4** (coarse; recompute at production).
- C_A = **0.051** (IND).
- At the planning orbit's |R| = 10⁻¹⁰ this gives **≤ 2·10⁻⁸**. The margin to 2.7·10⁻⁶ is about 100×. This conversion holds only with GAL_DTN_K0 = arb, where the Newton row B *is* the transparency defect up to (T).

**Newton's residual does NOT bound ρ_h,0.** The two other pieces are resolution quantities, invisible to |R|:
- (E): exterior ω above M;
- the out-of-space Galerkin defect (Z₁^c).

Plumbing on r300.npz (symbol k = 0 row, coarse) reproduces edge326 exactly:
- in-band 8.3·10⁻³ + F 2.8·10⁻²;
- band edge 0.104;
- r_int,h = 1.1·10⁻¹².
- Total 0.14: **FAIL**, as expected for that checkpoint.

## 4. Planning orbit estimate

- **In-space:** ≲ 2·10⁻⁸, which **meets the target**.
- **Band edge at M = 128, R = 300:** it needs S₀ ≤ 5·10⁻⁶ (the 6.8·10⁻⁶ threshold rescaled by 1.38/1.88). That requires ω₀|_R to decay to ≲ 10⁻⁸ relative above m ≈ 100. **Unmeasured.**
- **Z₁^c (interior out-of-space):** **unmeasured**, from the certinv2 run.

Verdict: **3.6·10⁻⁶ (now 2.7·10⁻⁶) is NOT implied by |R| = 10⁻¹⁰.** It hinges on (E) and Z₁^c.

## 5. Pod commands

```
cd /workspace/cyl/prod/final_proof/scripts/a347
python3 cs2_347.py
O=/workspace/R300_orbit_23_14_128_8_exact.npz
python3 rho347.py $O --k0tab=../gal/_dtncache/dtnK0arb_v1_M128_R300.0_Re65.0.npz \
  --oob=../a313/dtnK0arb_v1_M128_R300.0_Re65.0_oob313.npz --json=rho347_prod.json | tee rho347_prod.log
OMP_NUM_THREADS=14 python3 na347.py $O --k 1 | tee na347_prod.log   # dense LU 10 GB; gives N_A, G_S2
```

PASS criterion: (in-space + E + Z₁^c) · G_S₂ ≤ 0.05.

## 6. Owed

- A pressure Gram on S₂ in na347, which replaces the ‖p‖ ≲ ‖∇u‖ convention.
- Rigorous G_S₂ via the b8 enclosure.
- A proved collar constant for row A.

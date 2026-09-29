# ASM_RBWB — option (b): log-weakened k=0 output weight (asm_rbwb_, round 1, awaiting referee)
Pure math. The only computation was <1 s of arithmetic on the closed forms below. No MORNING_RUNS entry.
Setting (option b of asm-rb-decide-weight): Y0 = inf sup Ŵ²|G| (capped, h=1, NO R1); output e_L = sup Ŵ_L|ω₀|, with Ŵ_L := Ŵ/(1+ℓ), ℓ(ρ) = ln(1+ρ/R), ρ = |x| ≥ R.
Notation as in K0O/K0F/K0CAP: a = 12.5, b = a/4, d(z) = |z|−z₁, C_Φ = 18.195, |∇Φ(z)| ≤ C_Φ e^{−ad(z)/2}/|z|, z = x−y.
Majorant: K̂_L(x) = Ŵ_L(x) ∫_{|y|≥R} e^{−ad(z)/2}|z|⁻¹ Ŵ(y)⁻² dy.

## 1. Region F (|y| ≥ max(R, ρ/2)) [PROVED]
K0CAP §1 (accepted) gives Ĉ_F = 43.018 for Ŵ output. Dividing by 1+ℓ ≥ 1 only helps. So Ĉ_F^L ≤ 43.018.

## 2. Region N = C_I region (R ≤ |y| < ρ/2, only when ρ ≥ 2R) [PROVED]
The cap makes the output weight isotropic: s ≤ h = 1 gives Ŵ(x) ≤ √(2(1+ρ)). The K0O case split is not needed.
- |z| ≥ ρ/2, and |z| ≤ 3ρ/2.
- d(z) ≥ z₂²/(3ρ) for every z in the region. If z₁ > 0: d = z₂²/(|z|+z₁) ≥ z₂²/(2|z|). If z₁ ≤ 0: d ≥ |z| ≥ z₂²/|z|.
- Ŵ(y)⁻² ≤ 1/(1+|y|) ≤ 1/(1+max(R,|y₁|)).
Integrate over y₂ first (Gaussian, β = a/(6ρ)), which gives ≤ √(6πρ/a)/(1+max(R,|y₁|)). Then over |y₁| < ρ/2:
  ∫ dy₁/(1+max(R,|y₁|)) = 2[R/(1+R) + ln((1+ρ/2)/(1+R))] ≤ 2(1+ℓ).
Hence
  K̂_N^L ≤ √(2(1+ρ))/(1+ℓ) · (2/ρ) · √(6πρ/a) · 2(1+ℓ) = 4√2·√(6π/a)·√(1+1/ρ),
  **Ĉ_I^L = Ĉ_N^L ≤ 4√2√(6π/a)√(1+1/(2R))** = 6.955 (R=200), 6.981 (R=50).
Remarks:
- Without the 1/(1+ℓ), the same proof gives O(1+ℓ). This matches the K0CAP §2 lower bound c·ln ρ, so the log is sharp: the log weight is exactly the right weakening.
- The bound is smaller than the uncapped C_I = 54.06, because the cap removes the √(1+d(x)) output growth.

## 3. Totals [PROVED; arithmetic only]
| R | Ĉ_tot^L = 43.018 + Ĉ_N^L | C_Φ·Ĉ_tot^L |
|---|---|---|
| 200 | 49.97 | 909.3 |
| 50 | 50.00 | 909.7 |
So sup_{|x|≥R} Ŵ_L|ω₀| ≤ 909.7·sup_{|y|≥R} Ŵ²|G|. This covers the whole-plane kernel only, with no cylinder/Γ correction (as in K0O/K0F); the K0CYL C_D is for W/Ŵ and was not redone for Ŵ_L.

## 4. Lip rows under option (b)
k=0 row, flux G = Σ_j ω_{−j}∇^⊥ψ_j, measured in Ŵ²:
- j ≠ 0 (and the ±1 exterior coupling) [PROVED]: Ŵ²|ω_{−j}||∇ψ_j| ≤ (Ŵ³V·Ŵ²V)⁻¹Ŵ²·d·a₁ = (Ŵ³V²)⁻¹·d·a₁ ≤ (1+r)^{−3/2−2σ}·d·a₁. At σ = 1/4, on r ≥ R:
  **L_ext(j≠0) ≤ 4C_Φ Ĉ_tot^L (1+R)^{−2} = 0.090 (R=200), 1.40 (R=50).**
  These are finite and much better than R1's 130.8/366.9, because the Y0 weight is Ŵ², not W².
- j = 0 monomial Ŵ²|ω₀∇ψ₀| [PROVED NEGATIVE: option (b) FAILS here].
  (i) Necessity. Take h and k to be unit-scale bumps at a point x far out in the wake. They are Fix(S)-symmetrised, independent X coordinates (ω₀ and ψ₀ are coupled only through F, not in X), and their Hölder parts are O(1). A unit-scale compactly supported flux has Y0 inf-norm ≥ c·sup Ŵ²|G| (test against a bump φ). So Lip ≥ c·sup_x Ŵ²/(w_e w_a). With w_e = Ŵ_L forced by option (b), a finite Lip needs w_a ≥ c·Ŵ(1+ℓ) ≥ c·Ŵ.
  (ii) Undeliverable. In the wake, Ŵ = W to within 2e-5 (WD3). N57V (accepted) gives data with sup W²|g| ≤ 1, hence sup Ŵ²|g| ≤ 1, whose velocity has u₂ → c > 0 on the wake axis. So W|∇ψ₀| ~ √L, and a fortiori sup Ŵ(1+ℓ)|∇ψ₀| = ∞. K0G §2 (plausible) says that even sup|∇ψ₀| diverges logarithmically for Ŵ² data.
  Hence either ‖A‖ = ∞ in the a₀ row or the j=0 Lip row is ∞. The total k=0 exterior Lip is infinite. **No finite L_ext exists on option (b) as specified.** The log weight gains only a log; the j=0 gap is a full power Ŵ ~ r^{1/2}.
- k≠0 rows: the l=0 coupling Ŵ³V|ω₀||∇ψ_m| ≤ (1+ℓ)·e_L·a₁ is also off by an unbounded log. A fix needs a₁ in weight Ŵ²V(1+ℓ), which is plausible because the k≠0 kernels decay exponentially (NORM_RB §5(i)), but it is unproved. The j=0 pointwise term a₀·b needs a₀ in Ŵ, which fails as in (ii).

## 5. Verdict
- PROVED: Ĉ_I^L = Ĉ_N^L ≤ 6.96/6.98 and C_ΦĈ_tot^L ≤ 909.3/909.7 (R = 200/50). The k=0 e-row is finite under option (b), and the log is sharp.
- PROVED: the j≠0 L_ext ≤ 0.090/1.40.
- PROVED NEGATIVE (modulo accepted N57V and the sup ~ inf remark for unit bumps in (i)): option (b) FAILS at the j=0 monomial ω₀∇^⊥ψ₀, because it is a full r^{1/2} short, not a log. So the total L_ext is ∞.
- Remaining routes for the j=0 pair are the same as for R1: V-a moment seminorms, or a slice-mean split of ψ₀ (K0G §3). Either one must supply a₀ with weight ≥ Ŵ(1+ℓ), or a structural cancellation in ω₀∇^⊥ψ₀.
- Option (b)'s e-row constant (909.7) can be reused if such a split makes a₀ deliverable.

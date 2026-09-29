# mid_k0Fj_JCONV — j=0 convention for all rows (item mid-k0F-jconv, prefix mid_k0Fj_)
This is pure math. No runs were made; the numbers are hand evaluations. There is no MORNING_RUNS entry.
Notation: ν=0.04, W²=(1+r)(1+d), d=|x|−x₁, and D = mean drag per unit density = C_D (d_cyl=2, U=1).
ū₀ is the time-mean of the approximate orbit on r≥R. ā₀=sup_{r≥R}W|ū₀−e₁| and b̄₀=sup_{r≥R}W²|∇ω̄₀|.
The X norm is a SUM (ASM_THEOREM l.392), so max(â,b̂)(a+b) ≤ max(â,b̂)‖h‖_X holds without a factor 2 (this closes caveat C3 of mid-k0F-harmonics).

## 1. Coefficient under (J-a) [PROVED, algebra; reuses mid_k0Fh Lemma 1']
F₀ ≤ â·b(h)+a(h)·b̂ with â=max(ā₀, max_{j≠0}ρ^{-|j|}ā_j) and b̂ likewise.
The GRADOUT coefficient is **K_F·max(â,b̂) ≥ 650·max(ā₀,b̄₀)** (655 at R=50).

## 2. Neumann criterion under (J-b) [PROVED, abstract]
At row k let L_k be the Oseen-about-e₁ operator. Assume L_k⁻¹ maps pointwise W³ data f to a(ω) ≤ C_a(k)F and b(ω) ≤ C_grad(k)F, with F=sup W³|f|.
The Oseen-about-ū₀ operator is L_k^s = L_k + P, where P h = (ū₀−e₁)·∇ω_h + h·∇ω̄₀. Pointwise, sup W³|Ph| ≤ ā₀ b(h) + a(h) b̄₀.
Hence ‖L_k⁻¹P‖_{(a+b)→(a+b)} ≤ q_k := (C_a(k)+C_grad(k))·max(ā₀,b̄₀).
If q_k<1, the Neumann series gives constants C/(1−q_k). In particular K_F^s = K_F/(1−q_0) and C_grad^s(k) = C_grad(k)/(1−q_k).
If q_k ≥ 1, the Neumann series gives NOTHING. (J-b) then needs a non-perturbative inverse of Oseen-about-ū₀.
Consequence: (J-a) and (J-b) have the SAME smallness requirement, C·max(ā₀,b̄₀) < 1 with C ∈ {650, 467 (float), ~150 (true, est.)}. So the choice of convention does not matter for feasibility.

## 3. Size of ā₀ and b̄₀ [model computation PROVED; that it is the leading term is ESTIMATED]
Take the Oseen wake model u₁−1 = −A x^{-1/2}e^{-η²}, with η=y/√(4νx) and A=D/√(4πν) (momentum deficit D).
- On the axis y=0 we have d=0 and W=√(1+x). So W|u−e₁| = A√((1+x)/x) > A for every x.
  Hence **ā₀ ≥ A, independently of R**. W|u−e₁| is scale-invariant along the wake, so enlarging R cannot make ā₀ small.
- With ω ≈ −∂_y u₁: |∇ω| ≈ A x^{-3/2}(4ν)^{-1}|4η²−2|e^{-η²}, and d=2νη².
  So W²|∇ω| ≈ A/(4ν√x)·(1+2νη²)|4η²−2|e^{-η²}. The max over η is at η=0, where the bracket equals 2 (at η²=1.5 the bracket is ≈1.0).
  Hence **b̄₀ ≈ A/(2ν√R)**.
- C_D=1.4 (the value used elsewhere, e.g. A2_FARWAKE): A = 1.4/√(0.50265) = **1.97** (1.83–2.12 for C_D=1.3–1.5).
  b̄₀ ≈ 1.74 (R=200) and 3.48 (R=50).
- ESTIMATED: that the time-mean of the orbit has this leading asymptotic. It is classical for steady 2D wakes. For the mean of a periodic orbit, the Reynolds-stress correction is also unproved.
  PROVED (for any field whose far wake contains this profile): ā₀ ≥ A.

## 4. The F₀ coefficient and the verdict
**F₀ ≤ max(â,b̂)‖h‖_X.** GRADOUT coefficient = 650·max(ā₀,b̄₀,…) ≈ 650·1.97 ≈ **1.28e3 (R=200)** and 655·3.48 ≈ **2.28e3 (R=50)** [ESTIMATED values; formula PROVED].
q_1 ≥ 467·1.97 ≈ 920 (float C_grad), or ~300 with the estimated true C_grad.
Smallness would need ā₀ ≲ 1.5e-3, i.e. D ≲ 1e-3: three orders below the physical drag.
VERDICT: neither (J-a) nor (J-b) closes perturbatively. This is a no-go for the j=0 wake term on r≥R in the current sup-weighted X, and it holds at every R, because ā₀ is scale-invariant and C_grad ~ 1/δ is intrinsic (mid_k0F §2(v)).
What would close it:
- a non-perturbative exterior inverse of Oseen-about-ū₀ (Guillod–Wittwer type, with the wake built into the kernel); or
- a norm in which the wake coupling gains a factor, e.g. separate transverse/streamwise weights on ∇ω_h. That second option is OPEN.
This is an asm_ decision. Flag it as BLOCKING for N5.6/GRADOUT.

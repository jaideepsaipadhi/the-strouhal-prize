# 142 — The k ≠ 0 kernel constants Λ_R(k), Λ_c(k) made interval-rigorous (far region in arb), and tightened at low k

2026-09-28, round v27, item A ("k ≠ 0 kernel (99)"). This answers REFEREE_LOG "99/91" issue 1 and uses 79 §1 as the float reference.

**02_LEAF_LEDGER.md was not edited, and neither was any other proof file.** New files: this document and `scripts/ka_core.py`, `scripts/ka_kernel.py`, `scripts/ka_planch.py`, `scripts/ka_table.py`, `scripts/ka_selftest.py`, `scripts/ka_pod.sh`. The outputs are `scripts/ka_out/ka_k{k}.{json,npz}`, `scripts/ka_planch.json`, `scripts/ka_table.json`, `scripts/ka_table_local.log` and `scripts/ka_selftest.log`.

Labels:
- **PROVED**: a written proof.
- **C-R**: every transcendental number comes from python-flint arb and is rounded up. The rest is IEEE float arithmetic (+ − × ÷ √, min/max, table lookups) with explicit rounding slack (§3.5).
- **IND**: an indicative number.
- **OPEN**.

Ω̄ = 0.436271 is the same point value as in 99; every script takes Ω̄ as an argument.

## 0. Verdict

| # | item | result | label |
|---|---|---|---|
| 1 | **Lemma F (new): \|𝔈_k(z)\|_F = \|L_k(z)\|_F exactly.** Here L_k = Hess Δ⁻¹G_λ, and 𝔈_k = tr(L)I − L | The scalar term √2\|G\| of 99's majorant is not needed. For a 2×2 symmetric matrix, tr(M)I − M has the same Frobenius norm as M | PROVED; checked to 1e-16 (T2) |
| 2 | **Far-region pointwise majorant, now arb.** B_k(z) = min(L0(z), (kΩ̄)⁻¹[√2/(2πr²) + A(z) + C(z)]) is directional (it depends on s = r − z₁, not only on r). A is in closed form (Bessel K₀, K₁), C ≤ min(2/(πrs), ℓ_C(r)), and L0 is closed-form plus an exact-Frobenius upper Riemann sum near the axis | Every constant is arb and rounded up: F3 = sup f₃ ≤ 2.0000000000000005, H0 = sup f₃u^{−3/2} ≤ 0.75557, and the Bessel values come from arb (K₀ via K₂ − (2/x)K₁, because arb's K₀ is loose for x ≈ 30–60). **This replaces 99's float ℓ₁ table (h̄ grid, estimated quadrature, observed monotonicity)** | PROVED + C-R |
| 3 | **Half-plane Plancherel (new).** For every \|x\| ≥ 100, x − C lies in the half-plane {z·x̂ ≥ 0}, so ‖𝔈_k(x−·)‖²_{L²(C)} ≤ Q_k² := P_k²/2 + P_eP_o. P_e and P_o are the even and odd parts of 𝔈_k, both 1-D arb integrals | Q/P = 1.000 (k = 1), 0.989 (16), 0.927 (64), 0.840 (256), 0.833 (289), 0.776 (1100) | PROVED; values C-R |
| 4 | **Certified Λ_R(k)** = max over x-cells of W·√min(Q_k², cell sum), together with a proved far tail D ≥ D_T | **419.5 / 132.5 / 23.36 / 21.72** at k = 1 / 16 / 256 / 290 (99: 1931 / 162.1 / 28.35 / 26.56; 79 float: 239.6 / 72.6 / 18.2 / —) | C-R |
| 5 | **Certified Λ_c(k)** (circles 98, 99) | **487.6/564.0, 155.7/288.8, 9.73/18.06** at k = 1, 16, 256 (99: 6379/9011, 365/612, 21.4/31.5; 79 float: 159, 12.4, 0.37) | C-R |
| 6 | Target "within ×1.5 of 79's float" | Reached at k ≥ ~200 (×1.28 at k = 256). **Not reached at low k:** ×1.75 (k = 1), ×1.82 (k = 16), ×3.5 for Λ_c(1). The gain over 99 is ×4.6 (Λ_R(1)) and ×16 (Λ_c(1)) | REDUCED (§6: minimal missing inputs) |
| 7 | Table k = 0…1100 | The machinery is complete: nodes and the staircase are rigorous by monotonicity in k (§3.6). **Locally only nodes k = 1, 16, 256 were run** (`ka_table_local.log`; the staircase is coarse). The full table is **one pod command** (§4.2, ≤ 32 cores) | C-R once run |
| 8 | sup_{290≤k≤1100} Λ_R | ≤ 25.60 on the 3-node staircase (P fallback between nodes); ≤ **21.72** where Q_k was computed. 99 had 26.57 | C-R |
| 9 | k = 0 | The grid part runs (node 0 is in the pod list). The far tail is **not** covered: there is no 1/λ, and the k = 0 wake does not decay (79 §1.4). It stays on 66/79's float value | OPEN (not this item) |

**Net.**
- Referee issue 1 is **closed**: no float-estimated quantity remains in the far region. The far tail is a proved monotone bound (§3.4), and the near region is either the arb cell sum or arb Q_k.
- Λ_R and Λ_c are rigorously smaller than 99's at every computed k. Λ_c improves the most (×16 at k = 1).
- The ×1.5 target is met only at large k. At low and moderate k the binding term is W(θ)·Q_k at the body, because Q_k does not see the wake direction. Next to the axis, the pointwise majorant has no e^{−κr} damping. §6 names the two inputs that would close the gap.

## 1. The pointwise majorant [PROVED]

Notation: λ = ikΩ̄, μ = kΩ̄, G_λ = (2πν)⁻¹e^{az₁}K₀(qr), Ψ_t = Δ⁻¹Γ_t. For z = re^{iφ}, s := r − z₁ = r(1 − cos φ), and w(t) = z − te₁.

**Lemma F.** Let Φ = Δ⁻¹G_λ and L = Hess Φ = ∫₀^∞e^{−λt}∂∂Ψ_t(w(t))dt (12's heat–Leray representation). Then 𝔈_k = P G_λ = G_λI − L, and tr L = ΔΦ = G_λ. So 𝔈_k = tr(L)I − L. For a 2×2 (complex) symmetric M, tr(M)I − M = [[M₂₂, −M₁₂], [−M₁₂, M₁₁]], and therefore **|𝔈_k|_F = |L|_F**. ∎

Check (T2, QAWO quadrature): |𝔈| = |L| and |tr L − G|/|L| ≤ 1e-14 at 27 points.

Consequence: 99's √2|G| + |L| overcounts. Along the wake, P projects out the e₂ direction and |𝔈| ≈ |G|, so the old sum cost ×2–3 there.

**Lemma D (direct).** |L(z)| ≤ ∫₀^∞|∂∂Ψ_t(w)|_F dt. The integrand is exactly q(u)/(8πνt), with u = |w|²/(4νt) and q(u) = √((1−(1+2u)e^{−u})² + (1−e^{−u})²)/u ≤ min(√2, √2/u).
- (a) With q ≤ √2·min(1, 1/u): L0 ≤ √2(π − |φ|)/(2πr sin|φ|), because ∫₀^∞dt/|w|² = (π − |φ|)/(r sin|φ|).
- (b) The radial worst case |w| ≥ |r − t| gives **ℓ₀(r) = √2[1/(π(t₊ − r)) + log(t₊/r)/(4πν)]**, with t₊ = r + 2ν + 2√(νr + ν²). This is closed form; T1 checks it against quadrature.
- (c) Near the axis (rows r ≤ 60, φ* < 0.23): an upper Riemann sum Σ q̄(u_lo)(t_b − t_a)/(8πνt_a). q̄ is the arb suffix-sup envelope of q, and u_lo comes from the exact cell-to-(t, 0) distance minus the half-width of the t-interval (1-Lipschitz). The ends are [0, t₁] ≤ √2t₁/(2π(r₀−t₁)²) and [T, ∞) ≤ √2/(2π(T − r₁)).
- (c) is 15–25% below min((a), (b)) on the axis. For example, at k = 1, r = 0.5, φ = 0 the cell bound is 2.62, against 3.22 before and a true value of 1.92.

**Lemma I (one integration by parts, as in 99 K3).** |L(z)| ≤ μ⁻¹[√2/(2πr²) + A(z) + C(z)], where:
- **A (closed form, new):** ∫₀^∞ν|∂∂Γ_t(w)|_F dt ≤ ∫(2u+√2)e^{−u}/(8πνt²)dt (because √((2u−1)²+1) ≤ 2u + √2). Writing u = t/(4ν) − z₁/(2ν) + r²/(4νt) and using ∫t^{s−1}e^{−pt−q/t} = 2(q/p)^{s/2}K_s(2√(pq)):
  A = (8πν)⁻¹[e^{−as}(2√2/r)e^{ar}K₁(ar) + ν⁻¹(2e^{−as}E₂(ar) + 2(se^{−as})e^{ar}K₁(ar)/r)], with E₂(x) = e^x(K₀ + K₁(1/x − 1)).
  T1 confirms it to 1e-8 (1e-5 at 1e-180-sized values).
- **C:** |∂³Ψ_t|_F = f₃(u)/(π|w|³) ≤ min(F3/(π|w|³), H0/(π(4νt)^{3/2})). The exact identity ∫₀^∞|w|⁻³dt = 1/(rs) gives C ≤ F3/(πrs). On the axis, the split |t − r| ≷ δ gives ℓ_C(r) = min_δ [F3/(πδ²) + 2δH0/(π(4ν(r−δ))^{3/2})].
- 99's radial ℓ₁ ≈ 11/ρ is replaced by a directional bound. Off the axis it decays like 1/r².

**Cell supremum.** Every factor is non-increasing in r and in s:
- e^xK₁(x) and e^xK₁(x)/x decrease (integral representation);
- e^x(K₀ − K₁) increases, so E₂ on a row is ≤ e^{x₀}K₁(x₀)/x₀ + e^{x₁}(K₀−K₁)(x₁);
- se^{−as} is replaced by its suffix-sup S₁;
- ℓ₀ decreases;
- (π−φ)/sin φ decreases on (0, π).

s = r(1 − cos φ) increases in r and in |φ|. So the supremum over a polar cell [r₀, r₁] × [φ*, φ* + Δ] is B at (r₀, s_min = r₀(1 − cos φ*)), with φ* = min|φ| on the cell. This is `ka_core.B_row`. T2b confirms that the cell values bound |𝔈| at 27 points, with ratios 1.37–2.4 at k = 1 off the far wake.

**Monotone in k.** B_k = min(L0, μ⁻¹·J), and L0 and J do not depend on k. So B_k, and every cell sum and tail built from it, is non-increasing in k. This is proved.

**Disk |z| < 1e-5.** ∫ ≤ ∫ℓ₀² ≤ 2π(2/(16π²ν²))(ε²/2)(L² + L + ½), with L = log(eT₊/ε). The value is 5.02e-7 (arb). It is added whenever the x-cell touches C.

## 2. Half-plane Plancherel Q_k [PROVED; C-R]

For |x| ≥ 100 and |y| ≤ 100, z = x − y satisfies z·x̂ ≥ |x| − 100 ≥ 0. So x − C ⊂ H := {z·x̂ ≥ 0}.

Split 𝔈 = e + o (even and odd in z). Then |𝔈(z)|² − |𝔈(−z)|² = 4Re⟨e, o⟩_F. By Cauchy–Schwarz and ∫_H|e|² = ½‖e‖²,

 **∫_H|𝔈|² ≤ ½P² + ‖e‖‖o‖, with ‖e‖², ‖o‖² = (P² ± Re X)/2** and X = (2π)⁻²∫d₊⁻¹d̄₋⁻¹dξ, where d± = ν|ξ|² + i(μ ± ξ₁).

The ξ₂ integral is closed form: π/(ν²√c₁√c₂(√c₁ + √c₂)), with c₁ = ξ₁² + i(μ+ξ₁)/ν and c₂ = ξ₁² − i(μ−ξ₁)/ν. Re c > 0 off ξ₁ = 0, so there is no branch crossing. The tails beyond |ξ₁| > 1e5 are ≤ π/(2ν²X²).

`ka_planch.py` computes P_k (identical to 99's) and Q_k. Q/P runs from 1.000 (k = 1) to 0.776 (k = 1100). The bound is direction-free; §6 explains why that is now the binding loss.

## 3. Cell sums, tail, and the float stage

### 3.1 Cells
- **z-cells:** 8192 angular cells (Δ = π/4096, exact in the proof) × rows r ∈ {[0, 1e-5] (the disk), geometric ×1.03 to 2, step 0.05 to 30, geometric ×1.0025 to D_T + 101}.
- **x-cells:** D-cells 100 + {0, 1e-5·2^j} up to 100.33, then step 0.4 to 200, then ×1.005 to 400 and ×1.01 to D_T. θ-cells are 4Δ wide, θ ∈ [0, π] (B, W and C are even in x₂).
- **W on a cell:** W² ≤ (1 + D₁)(1 + D₁(1 − cos θ_hi)), with 1 − cos from arb.

An earlier run used D-cells 10 wide and gave 617 at k = 1. That was the collar inflated to width 12, and it is why the D-step is now 0.4.

### 3.2 Windows [PROVED]
For a row [r₀, r₁] and a D-cell [D₀, D₁], |x − z| ∈ [98, 100] forces cos χ ∈ [g_min, g_max], where χ = θ − φ and g = (D² + r² − R²)/(2Dr):
- g_min is the minimum with R = 100. It lies on the box edges: there is no interior critical point, and the candidates are the corners, (D₀ or D₁, √(D² − R²)) and (√(r² − R²), r₀ or r₁).
- g_max is the maximum with R = 98, attained at the corners (g is convex, or monotone, along each edge).

The two χ-arcs become φ-index windows, widened by one cell on each side; this covers libm's acos error, which is ~1e-16 against Δ = 7.7e-4. T3 checks 20 000 random (x, y) pairs, including circles: every z-cell lies inside its window.

Circle weights: the arc of x − S_ρ inside the row has length ≤ ρ(acos c(D₀, r₁) − acos c(D₁, r₀)), with c = (D² + ρ² − r²)/(2Dρ), which is increasing in D and decreasing in r.

### 3.3 Sums
- Collar: N_C² ≤ Σ_rows Σ_window B²·|cell|, by prefix sums over the tripled circle.
- Circle: N_ρ² ≤ Σ_rows (arc weight)·(window max of B²), from a sparse table. Merged windows count twice.
- Λ_R(x-cell) ≤ W·√min(Q_k², N_C²) and Λ_c ≤ W·√N_ρ².

### 3.4 Far tail D ≥ D_T [PROVED]
- s is subadditive, so 1 + s_x ≤ 201 + s_z and W² ≤ (1 + D)(201 + s_z) for every y ∈ C.
- With the IBP branch, B ≤ β_c + β_d, where β_c = √2/(2πμr²) and r·β_d(r, s) ≤ γ(s) for r ≥ r_T = D_T − 100 (each piece of r·β_d is non-increasing in r).
- Minkowski gives √(W²N²) ≤ √(1+D)[β_c√(|C|(401+2D)) + √∫_C(201+s)β_d²].
- Layer cake over s: m(σ) := |{y ∈ C : s(x−y) ≤ σ}| ≤ min(|C|, 2w·39.80), with w = √(2σ(D+100) + σ²). The reason is that {s ≤ σ} is a parabola inside the strip |z₂| ≤ w, and a horizontal line meets C in total length ≤ 2√(100² − 98²).
- For S_ρ: arc length in a band ≤ 2ρ·acos(1 − 2w/ρ) ≤ 2π√(ρw), using acos(1 − x) ≤ (π/√2)√x.
- The result has the form √((1+D)(D+100)^q J/(D−100)²) + ..., which is decreasing for D ≥ 300. So the value at D_T bounds all D ≥ D_T.

Tails: 223.0 (k = 1, D_T = 2000), 26.7 (k = 16, D_T = 600), 2.14 (k = 256, D_T = 400). All are below the grid maxima.

### 3.5 Float stage [C-R]
- Every table value is float(arb.upper()) followed by nextafter. `up()` refuses a ball with relative radius above 1e-12.
- B_row uses fewer than 20 IEEE operations on non-negative numbers, followed by ×(1 + 1e-13).
- Prefix differences get an absolute slack of 3N·2.3e-16·(row total).
- The accumulation over ≤ 3000 rows and the final √ and W are covered by ×(1 + 1e-9).
- Lookups use the grid point below the argument, and the arguments are rounded down (×(1 − 2⁻⁵⁰)).
- The only libm call outside arb is acos in the window indices, and the one-cell widening absorbs it (§3.2).

### 3.6 k-staircase [PROVED]
Since B_k and the tails do not increase with k, a node k_i bounds every k ≥ k_i. The table uses the largest node ≤ k, together with Q_k at the exact k (Q_k ≤ P_k, and 99's arb P_k is the fallback where Q_k was not computed).

## 4. Results

### 4.1 Local runs (`ka_table_local.log`; nodes 1, 16, 256 only; Q_k at k ∈ {1, 2, 4, 16, 64, 256, 289, 290, 1100}, P_k elsewhere)

| k | node | **Λ_R** (grid / tail) | 99 | 79 IND | ratio to 79 | **Λ_c 98 / 99** | 99 | 79 IND |
|---|---|---|---|---|---|---|---|---|
| 1 | 1 | **419.5** (419.5 / 223.0) | 1931 | 239.6 | 1.75 | **487.6 / 564.0** | 6379 / 9011 | 159.1 |
| 4 | 1 | 242.9 (staircase) | 480.5 | 167.1 | 1.45 | 487.6 / 564.0 | 1900 / 2678 | 97.3 |
| 16 | 16 | **132.5** (132.5 / 26.7) | 162.1 | 72.6 | 1.82 | **155.7 / 288.8** | 365 / 612 | 12.4 |
| 64 | 16 | 54.8 (staircase) | 63.7 | 34.5 | 1.59 | 155.7 / 288.8 | 85.5 / 126 | 1.49 |
| 256 | 256 | **23.36** (23.36 / 2.14) | 28.35 | 18.2 | 1.28 | **9.73 / 18.06** | 21.4 / 31.5 | 0.37 |
| 290 | 256 | **21.72** | 26.56 | — | — | 9.73 / 18.06 | 18.9 / 27.8 | — |
| 1100 | 256 | 10.24 | — | — | — | 9.73 / 18.06 | — | — |

Where the maximum sits:
- At k = 1, 16 and 256 it is at D ∈ [100, 100.01], and **Q_k binds**: θ = 1.51, 2.86 and 3.14, with W = 98, 141 and 142.5.
- At k = 1 the pure cell sum gives 476, at θ = 1.40, which is 79's argmax angle.

The 3-node staircase is coarse:
- k = 6–15 inherit the node-1 tail (223).
- k = 17–255 inherit node 16's Λ_c.
- **The interim C_TA from this staircase (3.12e4) must not be used.** It is worse than 99's 2.35e4 only because of the missing nodes. The pod table (§4.2) is the deliverable.

### 4.2 Full table (pod command, ≤ 32 cores, ≈ 10 min, a few GB)
```
cd /root/cyl/prod/final_proof/scripts && bash ka_pod.sh 0.436271
```
The script:
1. computes Q_k, P_k for k = 1…1100 (Pool(32));
2. runs 60 nodes {0, 1, …, 14, 16, 18, …, 1097} (ratio ≈ 1.1) through xargs -P 32;
3. runs `ka_table.py`, which writes `ka_table.json` (Λ_R, Λ_c for every k = 0…1100, with node, grid and tail) and prints the C_TA SPLIT aggregate.

k = 0 comes out as grid-only and is flagged. If x̄ moves Ω̄, rerun with the new Ω̄.

## 5. Self-tests (`ka_selftest.py`, `ka_selftest.log`)
- **T1:** the closed forms for A, ∫|w|⁻³, ∫|w|⁻² and ℓ₀ against mpmath quadrature (PASS).
- **T2:** Lemma F (|𝔈| = |L|, tr L = G) and B ≥ |𝔈| at 27 points (k = 1, 16, 256). The true kernel comes from 12's heat–Leray integral, evaluated with QAWO Fourier quadrature.
  - The first mpmath version returned wrong values for oscillatory tails; they were caught against the IBP bound and QAWO.
- **T2b:** the same check for the certificate's actual cell values (B_row, including the exact-Frobenius table).
- **T3:** Monte-Carlo test of the windows.

The observed B/|𝔈| is 1.4–2.4 at k = 1 near the axis, and 10²–10⁴ at k ≥ 16 on the far axis, where there is no damping.

## 6. Status and minimal missing inputs

| item | status | evidence |
|---|---|---|
| Far-region kernel bound in arb (referee 99/91 issue 1) | **CLOSED (PROVED + C-R)** | §1, §3; `ka_core.py`, `ka_kernel.py` |
| Λ_R(k), Λ_c(k) rigorous at every k ≥ 1 | **CLOSED** at the computed nodes (1, 16, 256) and on the staircase; full table = pod command | §3.6, §4 |
| Λ_R, Λ_c below 99 | **CLOSED**: ×4.6 / ×16 at k = 1; ×1.22 / ×1.7–2.1 at k = 16 and 256 | §4.1 |
| Within ×1.5 of 79's float | **REDUCED**: met for k ≳ 200; ×1.75–1.82 for Λ_R at k ≤ 64; ×3.5–40 for Λ_c at k ≥ 1 | §4.1 |
| k = 0 | OPEN (grid only; far wake needs 79 §1.4's asymptotics in rigorous form) | §0 row 9 |
| sup_{k>1100}Λ_R (for E_x) | not in this table; 99's 26.57 stands. Adding 99's λ-interval P-envelope on [1100, 3000] to node 1097 would give ≈ 142.5·P_env | — |

**Minimal missing inputs for ×1.5 at low and moderate k.**
- (a) **Direction-resolved half-plane Plancherel h(θ)² = ∫_{z·e_θ≥0}|𝔈|².** For fixed ξ_⊥ the symbol is rational in ξ_e. The UHP poles are i|ξ_⊥| and one root of ν(σ² + τ²) + i(μ + σcos θ − τ sin θ), and they never cross the real axis. So ∫_{s≥0} is a finite residue double sum, and h(θ)² is a 1-D arb integral per θ. The upstream h(π) at low k is far below P/√2; the body maximum is W(θ)·Q_k with W(π) = 142.5.
- (b) **A damped majorant near the wake axis for k ≳ 8.** Use L = (λ + ∂₁)⁻¹∂∂(N + νG_λ). This follows from Φ̂ = (λ+iξ₁)⁻¹(−|ξ|⁻² + νĜ) and is verified algebraically, not numerically. The ν∂∂G piece carries e^{−κr}, and the ∂∂N piece is explicit, so it can be integrated by parts n times.

## 7. Self-referee (adversarial)
- **R1. Lemma F.** It uses only P = I − ∇∇Δ⁻¹ and tr Hess = Δ. L is complex symmetric, so the entrywise identity holds with moduli. T2 reproduces it to 1e-14 wherever the quadrature is reliable.
- **R2. Are the "closed forms" really upper bounds on cells?**
  - Each one is monotone in (r, s) or (r, |φ|), as argued in §1. E₂'s sign is handled by splitting it into monotone pieces, and se^{−as} by its suffix-sup.
  - L0-(c) is an upper Riemann sum. It uses the exact minimum distance from a polar cell to (t, 0), at r = clip(t·cos φ*, r₀, r₁), minus the t-half-width, and cos φ* is rounded up.
  - T2b checks it at 27 points.
- **R3. Bessel reliability.** arb's real K₀ has wide or erratic balls for x ≈ 30–60 at some precisions; one run produced ±1e12. This is detected by `up()` refusing balls wider than 1e-12 relative. K₀ = K₂ − (2/x)K₁ is used instead (tight at every x tested), with a precision ladder 200 → 1600.
- **R4. Windows and acos.** The single non-arb transcendental is libm acos in the index windows, and the widening is 1 cell (7.7e-4 rad). A strict reader who objects can replace it by arb acos; it is 2 calls per (row, D-cell), which is cheap.
- **R5. The tail's s-subadditivity** (1 + s_x ≤ 201 + s_z) is crude but proved (07 T1). Tails are ≤ 0.53× the grid maximum at every node run.
- **R6. Q_k's half-plane uses ‖e 1_H‖² = ½‖e‖².** This holds because |e(z)| is even. The upper bound of P_o² when Re X is close to P² (large k) uses the upper endpoint of the ball.
- **R7. The staircase** requires B_k to be non-increasing in k. That holds because k enters only as μ⁻¹ inside a min. It no longer holds if the scalar G-term of 99 is reinstated; it is not used here.
- **R8. What is still loose.**
  - (i) Q_k is direction-free (§6a).
  - (ii) There is no e^{−κr} damping in B for k ≥ 8. Λ_c suffers most (×23 at k = 16), but it enters C_TA with weight νΛ_c(√2+1)/Λ = 0.0123·Λ_c.
  - (iii) The D-cell width 0.4 inflates the annulus by about 20% in area on rows that cross it transversally.
- **R9. Not checked here.** The whole-table run (60 nodes) was not executed in the sandbox. Only nodes 1, 16 and 256 ran; each run is 150–190 s on 1 core.

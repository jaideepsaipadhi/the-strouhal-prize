# 50 — arb (COMPUTED-RIGOROUS) versions of the 39 d½ wall-block slots and the 40/45 wall-drift constants

2026-09-27. Re = 65, ν = 2/65, Ω = 0.42 (worst end, as in 39/40/45; see R10). α = ¾, B_α = 8.81881, θ* = 0.0893.
Inputs: 39 (Lemma K, L1–L5, Theorem S), 30 W1–W4, 40 §1–§3, 45 §1–§3, 19 §3, 21 §3.4, REFEREE_LOG 2026-09-28 (39–40) and (45–46), in particular 45-N1 (uncapped envelope) and N2 (C_W ≥ √2).
**02_LEAF_LEDGER.md was not edited.** No other document was edited. The b row (doc 44) belongs to another agent: `wallblock_arb.py` still prints b-row numbers, but they are **not** claimed here.

New / finished scripts (python-flint 0.9 + numpy; both take `--workers`):

| script | computes | sandbox test (2 cores) |
|---|---|---|
| `scripts/wallblock_arb.py` | 39's d½ slots G, m, f for each integer k (and the b row, not claimed) | k = 3 at N_out = 200: 54 s; k = 26 at full size: 920 s (on a loaded box); k = 287 at N_out = 200 / 400: 147 s / 223 s |
| `scripts/drift_arb.py` | kernel constants; Λ = sup_{k≥K}(…) (40 §3); P₁\*, q̂, D_fl (19 via `tail_gp2_arb.enclose`); M; the uncapped envelope chain f_n; Slip(f_n), Ξ(f_n), far pieces; the order-N bound (45 (B_N)) | K = 287, G_W ∈ {2, 3.95}, medium grid: 2 min after a 5.5-min GP stage (cached); K = 900, G_W = 11.22, coarse: 2 min |

Provenance: `wallblock_arb.py` was already on disk from the interrupted 50 run (02 l.590: "Not run (interrupted): … 50 wall-block arb"). This session audited it, reran it, added `--shard`, and wrote this document, which its comments cite as "50 §n". `drift_arb.py` is new.

Labels: PROVED / COMPUTED-RIGOROUS (C-R) / INDICATIVE / OPEN. **C-R here means "an arb/interval upper bound for the stated inputs".** Inputs that are themselves INDICATIVE (G_W, C_W, 19's C₀, G₀, C_osc, 30's q) stay INDICATIVE, and they are command-line parameters.

## 0. Status

| # | item | result | label |
|---|---|---|---|
| 1 | 39 Lemma K kernels A^r_n, A^θ_n (outer: K-ratio recurrences; inner: I-ratio backward recurrence) on every r-cell | ball evaluation, plus "midpoint + radius · derivative sup" (Gronwall), plus 39 L4 as an extra min for n ≥ 2 (§1.2) | C-R |
| 2 | Quadrature remainders | **None.** Every r-integral is an upper cell sum: width × (sup of the kernel on the cell ball). The wall cells [1, 1+10⁻¹⁰] and [1−10⁻¹⁰, 1], which 39 dropped (R7), are integrated in closed form (§1.4) | C-R |
| 3 | Dyadic Bernstein sums (39 Theorem S) | Exact block maxima of the arb kernels for n ≤ N; above that, closed-form maximisers of the L4 majorants per block; the infinite block sum is closed by a ratio test (§1.3). β_j uses arb; Σβ_j = B_α | C-R |
| 4 | **d½ slots G, m, f, each integer k** | sandbox k = 3 / 26 / 287: G **134.6 / 200.6 / 362.3**, m **631.6 / 920.5 / 1471**, f **66.06 / 62.40 / 60.76**. All are ≥ the floats of 39 (124 / 195 / 331; 618 / 905 / 1423; 65 / 61 / 60). At full size (k = 26) arb/float = 1.03 / 1.02 / 1.02 (§3) | C-R per k (k = 3, 287 at reduced N_out: valid bounds, not yet the pod numbers) |
| 5 | Finite k-range [1, K_max] | Enumeration of every integer k (`--kmin 1 --kmax K_max --shard i/n`). A k-interval (s-ball) mode was tried and dropped (§1.5) | pod job (§4) |
| 6 | **Large k (k > K_max)** | **Not obtained.** No rigorous argument covers k > K_max. What is missing is 39 §7(c): the s → ∞ limit of Theorem S with N_c ∝ s. §1.6 says why the cheap substitutes fail | **OPEN** |
| 7 | Kernel constants ∫u\|K₁(κu)\|, M₂, L_g, m₀, ∫u\|K₀(κu)\| | **2.4130 / 4.4988 / 4.5477 / 3.8685 / 1.7528** (upper bounds; floats 2.3901 / 4.444 / 4.478 / 3.821 / –) | C-R |
| 8 | Λ(K) = sup_{k≥K}[G_A(T+N₀) + Dir] (40 §3, η = 0) | the sup over **all** k ≥ K comes from an s-interval cover plus an s-free majorant for s ≥ 20 s_K; 40 had a 4-point grid (§2.3). K = 287, C_A = √2: **9.585 (G = 2), 14.77 (G = 3.95)** (float 9.444 / 14.55) | C-R (was INDICATIVE) |
| 9 | 19's P₁\*, q̂, D_fl at K | from `tail_gp2_arb.enclose` on c-intervals covering [0, C₀/(2√(νKΩ))], with H ≤ G₀ℓP₂ (cap dropped). Monotone in k, so K is the worst harmonic (§2.4). Sandbox (coarse, 20 intervals, habs 0.05): P₁\* ≤ 3.414, q̂ ≤ 0.631, D_fl ≤ 30.03 (float 2.764 / 0.500 / 24.31). One fine interval at the top of the c-range: P₁ ≤ 2.842 (habs 0.005) | C-R given C₀, G₀, C_osc |
| 10 | M = Λ·D_fl/(1−q̂) | K = 287: 780 / 1202 (G = 2 / 3.95, coarse GP; float 459 / 708). The excess is almost all the coarse GP stage (§3.2) | C-R given inputs |
| 11 | Envelope chain (45 §2, **uncapped, per referee N1**), Slip(f_n), Ξ(f_n), far pieces, order-N bound with the near/far cut at t = T_cut (45 §1) | K = 287, medium grid: **δq ≤ 0.01890 (G_W = 2, N = 5)** (float 0.01417); **δq ≤ 0.661 (G_W = 3.95, N = 4)** (float 0.356). With the float M substituted, the arb chain alone is ×1.13 / ×1.16 the float. K = 900, G_W = 11.22, coarse: **q + δq ≤ 0.361** (float 0.27) | C-R given G_W, C_W and s = s′ = s_K (item 12) |
| 12 | Uniformity of Slip/Ξ over the source and intermediate harmonics (45 R7) | Not addressed; all harmonics are taken at K, as in 45 | INDICATIVE (unchanged) |

**Bottom line.**
- **The d½ wall-block slots are C-R per harmonic.** They enclose 39's floats with 2–3% slack at full size. A pod enumeration makes them C-R on any finite range. **Large k is OPEN.** This is the one gap in item (1), and I did not close it.
- **Every drift constant of 40/45 is now an arb computation with G_W and C_W as inputs** (and 19's C₀, G₀, C_osc). This includes a genuinely rigorous sup over k ≥ K for Λ. The only non-rigorous step left in the chain is 45's R7: all harmonics are evaluated at K.
- **At sandbox resolution the rigorous numbers are ×1.3–1.9 above the floats**, almost entirely because of the coarse GP stage. At K = 287 the rigorous q + δq is 0.804 at G_W = 3.95 (float 0.499). So the 45 threshold "G_W ≲ 3.95" is **not yet certified**. The pod run (§4) is expected to cut the GP excess to ≈ 3% (item 9), but the certified threshold is whatever that run prints.

---

## 1. `wallblock_arb.py` (39 → C-R)

### 1.1 Frame
- Per integer k: s = √(kΩ/ν) is a tight ball, κ₀ = s e^{iπ/4}, λ = νκ₀², precision 128 bits.
- Radial axis:
  - outer cells y ∈ [10⁻¹⁰, 101] (geometric, ratio `--rout` 1.02, a break at 99 for the collar weight ×1.05, as in 39);
  - inner cells t ∈ [10⁻¹⁰, ½] (ratio `--rin` 1.03, width ≤ `--hin`/s, a break at 0.2 for the m-slot Piola shell);
  - two analytic wall cells.
- Every cell integral is (cell width) × (upper bound of the integrand on the cell ball).
- The data profiles of 39 §4 (L²θ means of W^{−2}, W^{−1}; Hölder profiles h(r) with 3.42, π^{1/4} ≤ 1.34, 1.71, 19.5) are evaluated on the cell ball in arb.

### 1.2 Kernels [C-R]
- **Outer (r = 1 + y).** Start from u_n = z K_{n+1}(z)/K_n(z) at z = κ₀ (forward recurrence u_n = κ₀²/u_{n−1} + 2n, stable).
  - At z = κ₀r, write Δ_n = u_n(κ₀r) − u_n(κ₀). Then Δ_n = (κ₀²y(2+y)u_{n−1}(κ₀) − κ₀²Δ_{n−1})/(u_{n−1}(κ₀r)u_{n−1}(κ₀)), with no cancellation.
  - g_n = r^{−n}E_n and D_n = r^{−n}(1 − E_n), with E_n = Π(1 + Δ_m/u_m).
  - Near the wall, the y-scaled form ε_n = (1 − E_n)/y is run backward from a rigorous tail disk at M ≥ 2N + 2⌈|z|⌉ + 12. The disk comes from |u_m| ≥ 2m(1 − ε), m ≥ M − 1, by induction, together with the telescoping sum Σ_{m≥M}ρ_m/y = κ₀²(2+y)/(4(M−1)) + disk.
  - K₀, K₁ use arb's `hypgeom_u` representation, cross-checked against `bessel_k`, keeping the tighter ball. (arb's acb `bessel_k` loses accuracy near |z| ≈ 35–45 on the diagonal.)
  - p₀ = K₁/K₀ on each sub-ball of the cell is enclosed a priori through the Riccati ODE p₀′ = p₀² − p₀/w − 1, by a first-exit argument: if T(P) ⊂ P, the trajectory stays in P.
- **Inner (r = 1 − t).** q_n = I_{n+1}/I_n comes from the backward recurrence q_{n−1} = 1/(2n/z + q_n), started in the disk |q_M| ≤ |z|/M. That disk is invariant whenever (n+1)(n+2) ≥ |z|²:
  - |q_{n+1}| ≤ |z|/(n+1) ⇒ |q_n| ≤ |z|(n+1)/(2(n+1)² − |z|²) ≤ |z|/n. ∎
  - It also gives the r < 1 tail constant |zI_n′/I_n| ≤ n(1 + s²/m²) (n ≥ m, m(m+1) ≥ s²). This replaces 39 L3's N_in ≥ 0.62s² by N_in ≥ s + 2.
- **Kernel values.**
  - IK_n = 1/(κ₀(p_n + q_n)) (Wronskian) and R_n/λ = u_{n−1}/λ.
  - A^r_n and A^θ_n are then assembled as in 39 Lemma K.
- **Per-cell upper bound.** The minimum of three things:
  - (A) the ball evaluation on the whole cell;
  - (B) the value at the midpoint plus half-width × a derivative sup. The sup comes from Gronwall on d/dr log g_n, together with a scalar recurrence for sup|p_n′| (outer), and from (I_n(κr)·zI′/I)′ = I_n(κr)(z² + n²)/r (inner);
  - (C) for n ≥ 2, 39 L4 with m = n, which is PROVED for each n ≥ 2.
- If any of these is non-finite the script raises. It never silently drops a cell.

### 1.3 Split, blocks, tails [C-R]
- **Low part.** 0 < |n| < N_c = 2^j, j = 0…9: per cell Parseval, width·√(2Σ(|A^r_n|² + |A^θ_n|²)), times the L²θ datum profile.
- **High part.** For each dyadic block B_j:
  - blocks inside [1, N]: max over the block of the per-n arb upper bounds, separately for each polar component (Theorem S);
  - blocks beyond N: the L4 majorant e^{−Ln}(αn + β), maximised over the block in closed form (unimodal: the critical point n* = 1/L − β/α is checked against the block ends), until 2^J ≥ m and 2^J·L ≥ 4;
  - the remainder Σ_{j≥J} is ≤ 2 × (first omitted term), by the ratio test. The ratio is ≤ ½ once 2^J L ≥ 4.
- **f slot.** Parseval over all n. The tail beyond N comes from Σ n^j x^n in closed form (outer) and r^{2n} geometric (inner).
- **Arithmetic.** Float post-processing only adds, multiplies and takes square roots of non-negative, upward-rounded numbers, and every final number is multiplied by 1 + 10⁻⁹.
- The d½ factor is √6·√k (30 §1); n = 0 is 39 §4 (|a₀| ≤ (s+2)S/(νs²), etc.).

### 1.4 Wall cells [PROVED + C-R]
- On [0, 10⁻¹⁰] (either side), the majorant is integrated per dyadic block analytically, using ∫₀^w r^{−n} ≤ min(w, 1/(n γ)) and its y-weighted analogue, up to j = 64. After that comes a Σβ_i tail (BTAIL).
- This replaces 39's "dropped cell" estimate (39 R7).

### 1.5 Why no k-interval mode
- Evaluating the kernels on a ball of s (covering an interval of k, or of Ω) makes arb wrap K₀(κr)/K₀(κ) over a wide κ-ball. The near-wall enclosures are destroyed (the ball radius grows like s·|Δs|·y⁻¹ through the ε_n recurrence).
- So every integer k is its own run. This is complete for a finite range: harmonics are integers, and Ω is fixed per run (R10).

### 1.6 Large k — OPEN (what was tried, what is needed)
- **Structure.** The d½ bound is √6√k·F(s) with F built from s-dependent kernels. 39 measured slow growth ≈ s^{0.3}, with the scan capped at N_c ≤ 512 < N_out = 800.
  - For large s the optimal N_c is ∝ s, which needs N_out ∝ s. So neither the cost nor the bound is uniform with a fixed N_out.
- **Cheap routes that do not work:**
  - (a) Monotonicity in k: false, since the bound rises.
  - (b) An s-ball over [k_a, k_b]: fails by wrapping (§1.5).
  - (c) A pure-majorant closed form (L1 + L4 for every mode, no exact kernels):
    - the trace part near the wall is then |A^θ_n| ≤ r^{−n}/(2ν) for all n, so Parseval gives Φ ~ (ν√y)^{−1};
    - after the √k factor this is the pure-sup route of 39 §4, which grows like √k and crosses 4.68e3 near k ≈ 1e4;
    - the Hölder part needs the exact |IK_n| ≈ 1/(2√(n² + s²/…)) suppression for n < s, which L1 (≤ 1/(2n)) does not give.
- **What would close it.** Either:
  - a PROVED Debye-uniform bound |IK_n| ≤ c/√(n² + s²) together with a scaled (t = sy) version of Theorem S with N_c = c′s, i.e. 39 §7(c); or
  - 39 §7(b) (ρ_X < ρ_Y), which needs only a proved polynomial bound. But (c) gives only √k, and changing ρ is an architecture change (Z₀).

  Neither was done here.

## 2. `drift_arb.py` (40/45 → C-R with inputs)

### 2.1 Kernel masses [C-R]
- Fine u-cells: [10⁻⁴, 45], ratio `--kratio` (1.005 gives the §0 numbers).
- On each cell, |K_ν(κu)| ≤ min(K_ν(a/√2), |K_ν(κm)| + h·sup|K_ν′|), where:
  - K_ν(a/√2) is the real majorant from the integral representation (|K_ν(z)| ≤ K_ν(Re z), which is decreasing);
  - |K₀′| = |K₁| and |K₁′| ≤ K₀ + K₁/u at the real majorant.
- Cell masses use the exact ∫u, ∫u².
- For L_g, |f″| = |K₀ + K₁/(κu)| is taken at the midpoint plus a derivative sup.
- **Heads** [0, u₀] (all at x = u/√2): xK₁(x) ≤ 1; ∫₀^X xK₀ = 1 − XK₁(X).
- **Tails** [U, ∞): ∫_X^∞ xK₀ = XK₁(X); ∫_X^∞ xK₁ ≤ ∫x²K₁/X = XK₂(X); ∫x²K₁ = X²K₂(X).

### 2.2 Convolution 𝒞 on step envelopes [C-R]
- **Envelopes.** Every envelope is a non-negative step upper function on t = sy cells: [0, 10⁻⁶], then width `--dt1` up to t = 40, then `--dt2` up to T_cut = 200. It is 0 inside the disc (U = 0 there) and 0 beyond T_cut for the near part.
- **Evaluating 𝒞f on a target cell** [t_a, t_b] (or at the wall point t = 0):
  - Split the kernel into (u, φ) cells: coarse u-cells (ratio `--uratio`, sums of the fine masses, including the head cell), and φ-cells on [0, π] (doubled by symmetry). The weight is (2πνs)^{−1}·mass·2Δφ.
  - Get the reachable t-range from interval arithmetic of |z|² = r_x² + ρ² + 2r_xρ cos φ, with r_x ∈ [1 + t_a/s, 1 + t_b/s], ρ ∈ [u_a, u_b]/s, and cos φ over the φ-cell. The product term is min/max by sign; the result is padded by 10⁻⁹(1+|t|).
  - Use the max of f over that range, by an RMQ sparse table.
  - For u > 45: tail mass × max f.
- This is an upper bound for 𝒞f at every point of the target cell. There is no quadrature rule and no interpolation; a self-test is implicit, since total mass = ∫u|K₁|/(νs).

### 2.3 Λ = sup_{k≥K}[G_A(T + N₀) + Dir] [C-R]
- **Pieces.**
  - T = min(√(2πAB), B_α(2A)^{1/4}B^{3/4}), with A = M₂/(νs²) and B = L_g/(νs); T and N₀ = (s+2)m₀/(νs³) are decreasing in s.
  - Dir = ∫(‖w^θ‖₂ + ‖w^r‖₂)·min(G_A y, C_A)·ψ(1+y) dy, with 40's majorants w^θ_n = |R_n|n Dm_n/(νs²) and w^r_n = |R_n|r Dpm_n/(νs²), and |R_n| ≤ s + 2n + 2.
- **Monotonicity used** (all PROVED here):
  - Q_n(s, y) is increasing in y and in s. For s: ∂_sQ = (y/c)(1 − a²/((a+cs)(a+cs+csy))) ≥ 0, with a = n − 1, c = √2/3.
  - Q_n is decreasing in n, since x ↦ x·ln(1 + c/(x+b)) is increasing.
  - Q_n ≤ s²y(2+y)/(2(n−1+b)), from ln(1+z) ≥ z − z²/2.
  - g = min(e^{−b′y}, r^{−n}) is decreasing in y and s. s²/((n−1) + b s r) is increasing in s.
- **Evaluation.**
  - y-cells [0, 10⁻⁷] (closed form: ‖w‖ ≤ C y^{−1/2}), then geometric to Y_max = 3000.
  - Per cell, every factor is taken at the endpoint that makes it largest. The n-sum is explicit for n ≤ 8s_top + 400.
  - The tail n > N is closed form, from (s+2n+2) ≤ 3n and Q_n ≤ s²y(2+y)/(2(n−1)): ‖tail w^θ‖ ≤ min of the two geometric-moment forms, and w^r ≤ (r_b/r_a)w^θ + 3c_N r²qⁿ/ν.
  - y > Y_max uses ℓ² ≤ ℓ¹, Dm ≤ 2r^{−n}, g ≤ (e^{−b′y}r^{−n})^{1/2}, so ‖w‖ ≤ C₁/r + (exponentially small); then ∫C_A ψ r^{−1} ≤ C₁C_A 2^{−1/4}(4/3)R^{−3/4}.
- **sup over k ≥ K.**
  - s-intervals with edges s_K(1 + ε2^i), fine near s_K where Λ is largest.
  - On [20 s_K, ∞): s-free majorants, namely (s+2n+2)/s² ≤ (s_max + 2n + 2)/s_max², (s+2n+2)/(n−1+bs) ≤ max(value at s_max, 1/(√2/3)), and g ≤ e^{−b′ s_max y}.
  - Result (K = 287, G_A = 2): intervals decrease from 9.30 at [s_K, 1.002s_K] to 1.29 at [10.5, 20]s_K, and 0.334 on [20s_K, ∞). **So the sup is at k = K, now proved, not grid-observed as in 40.**

### 2.4 19's constants [C-R given C₀, G₀, C_osc]
- **Computation.** `tail_gp2_arb.enclose(c_lo, c_hi, ℓ)` gives uppers of P₁ and P₂ with weight 1 + 1.5ℓr, uniformly on each c-interval. The intervals cover c ∈ [0, C₀/(2√(νKΩ))], i.e. γ ∈ [0, C₀²/(νKΩ)] as in 19/40.
- **Formulas.** H = ∫m₁W·min(G₀ℓr, 2C₀) ≤ G₀ℓP₂; q̂ ≤ (G₀ℓP₂ + C_osc P₁)/√(νKΩ); D_fl = P₁/√(νΩ).
- **k ≥ K.** Both ℓ and the c-range shrink as k grows, and the weight is increasing in ℓ. So P₁(k) ≤ P₁(K), and q̂ decreases in k: **K is the worst harmonic**.
- **Resolution matters.** Wide c-intervals mismatch e^{c_hi r} against K(κ(c_lo)r). With 2 intervals, q̂ = 1.27 (useless); with 20 intervals at habs 0.05, q̂ = 0.631; one interval of width 0.0025 at habs 0.005 gives P₁ = 2.842 (float 2.764).
- `--gp-cache` stores the per-interval results, so later runs reuse them.

### 2.5 The chain [C-R given G_W, C_W; s = s′ = s_K]
- **Envelopes (45 §2, with referee N1: uncapped).**
  - f₀ = G_W y e^{−b′y}, with b′ = (√2/3)s_K. The cell sup is exact (unimodal, max 1/(eb′)).
  - f_n = G_W·y_b·𝒞f_{n−1}^near.
- **Near/far bound (45 §1, PROVED there), cut at T_cut:**

  δq_N ≤ M·Ξ(f₀^far) + Σ_{n=1}^{N} Slip(f_n^near) + M·Ξ(f_N^near) + Σ_{m=1}^{N}[Slip(f_m^far) + M·Ξ(f_m^far)].

  - The first term comes from 40's identity applied to d^far.
- **Slip** (Lemma S) = max(𝒞f(wall) + sup_ℓ Dir_ℓ(f), (s+2)·𝒞_{G}f(wall)).
  - Dir_ℓ for ℓ ≤ L = 8s + 400 is a matrix of per-cell sups of (s+2ℓ+2)(r Dpm_ℓ + ℓ Dm_ℓ)Δy/(νs²).
  - For sup_{ℓ>L}, closed forms are used, the least of three per cell: y(1+y)^{−ℓ} ≤ 1/(ℓ−1); ≤ y_b x^ℓ; and min(2, Q) ≤ 2, with sup_{ℓ≥L₀}ℓ^j x^ℓ in closed form. This is what keeps the wall cell (x = 1) finite.
- **Ξ(f)** = sup W(y)f/√K.
- **Far pieces.**
  - For t ≥ T_cut, 𝒞f(t) ≤ (νs)⁻¹Σ_i mass_i·max{f(t_z): t_z ≥ t − u_{i+1}}, which is valid because f^near = 0 beyond T_cut. This is evaluated on unit cells up to T_cut + 45.
  - Beyond that, W·y·XK₂(X) is log-decreasing: the rate (1/√2)X/(X+2) − 1/t − 0.6/s is asserted > 0.1. This gives the sup and ∫dy in closed form.
  - Slip^far uses the kernel mass beyond distance T_cut, and D\* = sup_{ℓ≥1, r≥r_cut}(s+2ℓ+2)r^{1−ℓ}(4ℓ + s/(√2/3)). The ratio of consecutive terms is decreasing, so the max is found before the first ratio < 1.
- **Size.** In the sandbox the far pieces total ≤ 2e-6 and M·Ξ(f₀^far) ≈ 1e-38.

## 3. Sandbox results

### 3.1 wallblock_arb (Ω = 0.42, θ* = 0.0893; float = 39 at N_out = 800)

| k | N_out | d½ G (float) | d½ m (float) | d½ f (float) | wall time |
|---|---|---|---|---|---|
| 3 | 200 | 134.6 (124) | 631.6 (618) | 66.06 (65) | 54 s |
| 26 | 800 (full) | **200.6** (195), N_c = 256 | **920.5** (905), N_c = 128 | **62.40** (61) | 920 s (box loaded by other tests) |
| 287 | 200 | 423.4 (331) | 1621 (1423) | 60.86 (60) | 147 s |
| 287 | 400 | 362.3 (331) | 1471 (1423) | 60.76 (60) | 223 s |

- Every arb number is ≥ its float, so the floats are enclosed.
- At full size the slack is ≤ 3%. At reduced N_out the bound is still valid but looser, because N_c ≤ N_out.
- Commands: `python3 scripts/wallblock_arb.py --k 26 --workers 2`; `--k 3 --nout 200 --ncex 200`; `--k 287 --nout 200|400 --ncex 200|400`.

### 3.2 drift_arb (K = 287 unless stated, Ω = 0.42, C_W = C_A = √2 per N2, C₀ = 1.5, G₀ = 2.5, C_osc = 0.25)
Command (medium grid; the GP stage used `--nc 20 --gp-habs 0.05`):

`python3 scripts/drift_arb.py --K 287 --GW 2,3.95 --N 5 --dt1 0.1 --dt2 1 --uratio 1.05 --nphi 180 --kratio 1.005 --nc 20 --gp-habs 0.05 --gp-cache GP.json --workers 2 --float-check`

| quantity | arb (upper) | float (gpw_expand / drift2_bound, same inputs, uncapped) | ratio |
|---|---|---|---|
| P₁\* / q̂ / D_fl | 3.414 / 0.631 / 30.03 | 2.764 / 0.500 / 24.31 | 1.24 / – / 1.24 |
| Λ (G = 2 / 3.95) | 9.585 / 14.77 | 9.444 / 14.55 | 1.015 |
| M (G = 2 / 3.95) | 780.2 / 1202 | 459.5 / 707.9 | 1.70 |
| δq, G_W = 2 (best N = 5) | **0.01890** | 0.01417 | 1.33 (chain alone 1.13) |
| δq, G_W = 3.95 (best N = 4) | **0.6607** (q + δq = 0.804) | 0.3559 (0.499) | 1.86 (chain alone 1.16) |
| K = 900, G_W = 11.22, coarse, 10 GP intervals | δq ≤ 0.2315, q + δq ≤ **0.361** | 0.1435 | 1.61 (chain alone 1.32) |

- Explicit Slip terms are ≤ 0.013 in total (G = 2), with a maximising ℓ of 22 → 6 as n grows. The terminal M·Ξ dominates, as 45 found.
- **Enclosure.** Every arb number is ≥ its float.
- **Where the excess sits.** Its main source is the GP stage (P₁ +24% at habs 0.05, against +3% at habs 0.005). Next is the envelope step inflation, 13–32% at these grids (target-cell width plus u/φ-cell range spreading, compounding over N).

## 4. POD (≤ 60 GB)

**(1) d½ slots, every integer k ≤ K_max.** Measured cost per k is 3–4 core-min at N_out = 400 (k = 287), and ≈ 15–30 core-min at N_out = 800 (k = 26 took 920 s on 2 loaded cores). Memory is < 0.5 GB per worker.
```
cd /root/cyl/prod/final_proof
for i in $(seq 0 7); do
  nohup python3 scripts/wallblock_arb.py --kmin 1 --kmax 287 --shard $i/8 --workers 14 --omega 0.42 \
      --json cert/wb_arb_$i.json > cert/wb_arb_$i.log 2>&1 &
done
```
- 8 × 14 = 112 workers, about 8 GB total. The estimated wall time for k ≤ 287 is **≈ 1–2 h** (≈ 70–140 core-h).
- k ≤ 3000 at the same N_out is **≈ 10× that** (cost ∝ number of cells ∝ s, plus N_in ≥ s + 2), but a large-k argument is still needed beyond it (§1.6).
- For k > 287, `--nout 1600` is advisable so that N_c ≈ 4s is reachable. The cost is ×3–4.
- The maximum over the shards is `max(json["max"])`.

**(2) Drift constants.** Run one process per G_W, all sharing the GP cache. The GP stage runs first, once.
```
python3 scripts/drift_arb.py --K 287 --GW 2 --nc 160 --gp-habs 0.005 --gp-hrel 0.02 \
    --gp-cache cert/gp_arb_287.json --workers 64 --gp-only  # GP stage only: ~4.9 core-h -> ~6 min
for G in 2 3 3.5 3.8 3.95 4; do
  nohup python3 scripts/drift_arb.py --K 287 --GW $G --CW 1.4143 --N 8 --dt1 0.05 --dt2 0.5 --uratio 1.02 \
      --nphi 720 --kratio 1.002 --nc 160 --gp-habs 0.005 --gp-hrel 0.02 --gp-cache cert/gp_arb_287.json \
      --json cert/drift_arb_287_$G.json > cert/drift_arb_287_$G.log 2>&1 &
done
```
- Per process: about 1.1e3 targets × 5e5 (u, φ) cells, so the stored ranges take ≈ 4.5 GB and 6 processes take ≈ 27 GB. The time is ≈ 30–45 min (N = 8).
- **Threshold scan in K** (as 45 §4.2): repeat the same with `--K 400 / 600 / 760 / 900 / 1050`, each with its own GP cache. Each K costs ≈ 10 min of GP on 64 cores plus ≈ 30 min per G.
- **Referee N3 variant:** `--G0 <G_W>`.

## 5. What changed relative to 39/40/45
- 39 R6/R7 ("float, not arb"; the dropped wall cell) are closed per k. 39 RC-28 #5, the n = 0, 1 b-row weights: `wallblock_arb` computes c_n exactly for n ≤ NCEX, including n = 0 and 1. That is b-row material, so it is handed to 44 and not claimed here.
- 40 R7 / §3 "monotonicity INDICATIVE (grid)" for Λ: **PROVED** via the s-cover (§2.3).
- 45 R5 (quadrature) is closed. 45-N1 is implemented (uncapped). 45-N2: the default is C_W = √2.
- 45-N3 is exposed as `--G0`. 45 R7 is **still open**.

## 6. Self-referee

| # | objection | verdict |
|---|---|---|
| R1 | "Floats in the geometry of 𝒞 are not arb." | The t-range comes from monotone min/max formulas in double precision, padded by 10⁻⁹(1+\|t\|), which is ≥ 10⁵ ulps. Only the choice of which cells to max over depends on them, and a wider range only raises the bound. **Survives.** |
| R2 | "Elementary majorants (Dm, Dpm, ψ, W, exp/log) are numpy, not arb." | Each is a composition of ≤ 30 glibc operations (≤ 1 ulp each). Q uses log1p, so there is no catastrophic cancellation; the worst relative amplification is ≈ (a+b)/b ≤ 1e3. Every result is multiplied by 1 + 10⁻⁹. **Survives, but it is float-with-margin, not ball arithmetic.** A spot check against arb at 20 (n, y) points could be added. |
| R3 | "The endpoint rule needs the monotonicity claims." | Q in y, s, n, and g, ρ in y, s, are proved in §2.3. (s+2n+2)/s² is decreasing in s. The Möbius bounds in n and s are monotone between their end values. **Survives.** |
| R4 | "sup_ℓ inside Slip, and the ℓ > L tail." | Rotation equivariance (45 R6) is unchanged. The tail bound is a sup of sums ≤ sum of sups, and all three branches are proved (§2.5). The wall cell uses the 1/(ℓ−1) branch. **Survives.** |
| R5 | "The uncapped envelope makes C_W irrelevant in the chain." | Yes, by design (N1). C_W enters only through Λ (as C_A) and M. **Survives.** |
| R6 | "G_A = G_W in Λ." | 40's G_A is the Wiener sum of sup\|∇U_j\| (full gradient). G_W sums sup\|∂_rÛ_{jm}\|. Neither dominates the other in general, so `--GA` is separate; the default equality is an input choice. **Flagged:** both are orbit data (List II #8). |
| R7 | "Harmonic uniformity (45 R7)." | Not addressed: all harmonics are at K. **OPEN**, as in 45. |
| R8 | "P₁, q̂ from tail_gp2_arb: are its weight and c-range 19's?" | Weight 1 + 1.5ℓr and c = √γ/2 with γ ≤ C₀²/(νKΩ) match `drift2_bound.gp`. H ≤ G₀ℓP₂ drops the 2C₀ cap, which is conservative. tail_gp2_arb itself was accepted as C-R in 42/19. **Survives.** |
| R9 | "wallblock_arb was written by an interrupted session; was it reviewed?" | Structure, frame, tails and assembly were read, and the d½ numbers were checked against floats at 3 values of k. Two points were not re-derived line by line here: the Gronwall derivative sups of outer_upper and the tail-disk constants of outer_seq_C. **An independent referee pass on §1.2 is required before the label is final.** The numeric agreement (2–3% above the floats) is consistent but is not a proof of those lemmas. |
| R10 | "Ω." | Everything is run at a fixed Ω (`--omega`). A certified proof needs the run at the orbit's Ω̄. An Ω-interval is not supported, for the same wrapping reason as §1.5. **Flagged.** |
| R11 | "Large k." | **OPEN** (§1.6). Without it the d½ slots are C-R only on the enumerated range. |
| R12 | "Sandbox resolution." | The §3 numbers are valid bounds at the stated grids. They are **not** the pod numbers, and the G_W ≈ 3.95 threshold is not certified by them (q + δq = 0.80 at 3.95). |
| R13 | "q = 4.36G/(KΩ) (30) is added as a float." | It is an input, labelled as such. It is not part of this certification. |

## 7. Proposed ledger lines (for 02; not edited here)
- **50 wall/drift arb:**
  - d½ wall slots G/m/f are C-R per integer k (`wallblock_arb.py`). Sandbox k = 26: 200.6 / 920.5 / 62.4 (floats 195 / 905 / 61). Pod enumeration for k ≤ K_max; **large k OPEN** (39 §7(c) needed).
  - Drift constants C-R with inputs (`drift_arb.py`): Λ's sup over k ≥ K is now PROVED at k = K; M, the uncapped chain, Slip, Ξ and the far pieces are arb.
  - Sandbox K = 287: δq ≤ 0.0189 (G_W = 2); at G_W = 3.95, q + δq ≤ 0.80 (float 0.50): the threshold is **not yet certified**; pod run pending.
  - Still open: 45 R7 (harmonic uniformity), Ω = Ω̄ runs, the referee pass on wallblock_arb §1.2.

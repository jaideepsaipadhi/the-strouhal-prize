# brec_ — block recursion bound for ||DF^-1|| over harmonics (math only; Sept 25)

Setting: DF = D + O on ⊕_k X_k, with D_k = L_k = ikΩ + A_0 (A_0 = linearization about the mean x_0, viscous part
included) and O_{k,k-m} = C_m = Adv(x_m), m ≠ 0. Vorticity form: C_m ζ = u_m·∇ζ + (K*ζ)·∇ω_m. Norms: Y_k = L², X_k = H¹.
ν = 2/Re = 0.04, Ω = 0.38249.

## 1. Per-block inverse without H-matrix (energy + ∂_t pairing, ROUTE_B_RESIDUAL r7 Lemma 1 on one harmonic)
L_k v = f. Real part: ν||∇v||² ≤ G_0||v||² + ||f|| ||v||  (u_0·∇ is skew, so drops out).
Imag part: kΩ||v||² ≤ ||f|| ||v|| + |Im<u_0·∇v, v>| + G_0||v||²  ≤ ||f|| ||v|| + U_0||∇v|| ||v|| + G_0||v||².
With Young (η > 0):   **α_k := ||L_k^-1||_{L²→L²} ≤ (1 + U_0²/(4ην)) / (kΩ − Y_0 − η)**,  Y_0 = G_0 + U_0 √(G_0/ν),
                      **β_k := ||∇L_k^-1||_{L²→L²} ≤ √((G_0 α_k² + α_k)/ν)**,  valid for kΩ > Y_0 + η.
Proved (standard energy argument; G_0 = sup of the non-skew stretching form of the mean flow).
Asymptotics: α_k ~ 1/(kΩ), β_k ~ 1/√(νkΩ). Note β, not α, controls C_m, since C_m costs a derivative.

## 2. Exact first-order smallness condition (block Neumann, right-preconditioned O D^-1)
||C_m L_j^-1||_{L²→L²} ≤ ||u_m||_∞ β_j + g_m α_j,   with g_m := ||(K*·)·∇ω_m||_{L²→L²} (weighted Biot–Savart, Lemma 2′; OPEN).
The tail |k| ≥ k_1 is invertible, with ||DF_tail^-1|| ≤ sup α_k/(1−θ), if
   **θ(k_1) = sup_{|k|≥k_1} Σ_{m≠0} ( ||u_m||_∞ β_{k−m} + g_m α_{k−m} ) < 1.**
The high-k tail is automatic: θ ~ Σ||u_m||_∞ /√(νkΩ) → 0. That needs kΩ ≫ (Σ||u_m||_∞)²/ν AND kΩ > Y_0.

## 3. Second-order (Schur) downward recursion toward the core
Given τ_{k+1} ≥ ||S_{k+1}^-1|| for the Schur complement on {j > k}, and dominant coupling m = ±1 (bandwidth K handled
identically with sums over the band):
   S_k = L_k − C_{-1} S_{k+1}^-1 C_{1},   **||S_k^-1|| ≤ a_k / (1 − ρ_k),  ρ_k = ||L_k^-1 C_{-1}||_{X} · ||C_1||_{X→Y} · τ_{k+1}**,
where a_k is a VERIFIED per-block bound (column-block certificate as in d5fast on the single block L_k, residual
||I − A_k L_k|| < 1; no comparison matrix is used, so cell Peclet is irrelevant). Condition: ρ_k < 1 at every step.
Because ρ is QUADRATIC in the coupling (~ (c_1 a_k)(c_1 τ_{k+1})), it is much weaker than θ < 1: it holds wherever
c_1 a_k ≲ 1. Fix(S) conjugation symmetry gives the k < 0 sweep for free; the sweeps stop at a core |k| < k_c,
which needs ONE coupled verified inverse, with S_{±k_c} entering as a bordered correction.

## 4. Estimates from existing data (orbit_Re50_64x32_R100_K3.npy; crude np.gradient on the (ξ,φ) grid, wake map ignored)
Real amplitude 2|x_k|:  sup|u_1| ≈ 0.39, sup|u_2| ≈ 0.019, sup|u_3| ≈ 0.0019 ⇒ Σ_{m≠0}||u_m||_∞ ≈ 0.41.
sup|∇ω_1| ≈ 0.29 (grid-coarse; ROUTE_B quotes |ω̄_1| = 1.25), taking g ≈ 0.33 with c_BS = 1 (indicative only).
Mean flow: U_0 = 1.18, G_0 ≈ 2.62 (from √(G/ν) = 8.1) ⇒ Y_0 ≈ 12.2, so the single-block validity threshold is k > 32.
θ(k) after optimizing η:  k=45: 7.0 | 50: 4.2 | 60: 2.2 | 80: 1.18 | 120: 0.66 | 200: 0.39.
⇒ **First-order block-Neumann about the mean flow closes only for k_1 ≈ 90–100**, which is WORSE than the time-dependent Lemma 1 (k_0 ≈ 32–36).
Reason: treating u_m·∇ as a perturbation throws away its skew-symmetry and costs 1/√ν. In the time-dependent pairing,
<u(t)·∇v, v> = 0 pointwise in t, so the oscillating advection costs nothing in the energy line.
Low k: FD block inverses 40–100 with c_1 = O(0.4–1.25) ⇒ θ, ρ ≫ 1. Recursion cannot reach k ≈ 0 (consistent with r6).

## 5. Verdict / recommended structure (proved vs estimated)
- PROVED (conditional on G_0, U_0, g_m being rigorous constants): the bounds in §1, the criteria in §2 and §3.
- ESTIMATED: all the numbers in §4 (old FD orbit, crude gradients, g_m with c_BS = 1).
- Best combination: tail k ≥ k_0 ≈ 36 by the TIME-DEPENDENT Lemma 1 (not block Neumann). Then the §3 Schur recursion
  downward from k_0 with verified single-block certificates, as long as ρ_k < 1. Then one coupled certificate on
  the remaining core |k| < k_c. Where k_c lands depends on the verified a_k, which do not exist yet (they need the spectral orbit).
- OPEN: g_m (weighted Biot–Savart constant); rigorous G_0 and U_0 on the NK center; verified a_k; whether ρ_k < 1 reaches
  k_c ≲ 8 (not predictable from data; if a_k ≈ 1/(kΩ) for k ≳ 5, then ρ ≈ (0.41·2.6/k)² < 1 for k ≥ 2).
- No MORNING_RUNS entry: no small computation is certain to close a gap (the a_k need the NK-center orbit, which does not exist yet).

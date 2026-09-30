# 198. (A-i) at Re = 65 with the similarity cost p; Biot–Savart loop; sup r^½|∇u₁| (H4′ Gap 2)

Parameters: Re = 65 on the diameter, radius 1, so **ν = 2/65 = 0.030769**; D = 1.3635; R₀ = 200; β = 13 < 1/(2ν) = 16.25.
Scripts: re65/agrp_r8a.py, agrp_f0off.py, agrp_r8b.py (mpmath intervals), run with PPL_NU=0.03076923076923077 PPL_D=1.3635;
scratchpad agrp_r8b_re65.py; gradu1.py (float).
**Note on ν.** Running these scripts with PPL_NU=1/65 gives *different* numbers, e.g. r8c's transferred threshold fails. That value of ν
is wrong for this geometry: the domain is r > 1, so Re_D = 2U/ν. Every Re = 65 number in 195–198 uses ν = 2/65.

## 1. Group-A inputs at Re = 65 (interval arithmetic; the formula chain is from A_ROUND4 §7b/r8a)
| quantity | Re = 50 (ν = 0.04, D = 1.52) | **Re = 65** |
|---|---|---|
| M0′ = sup\|f0_wp\| | 0.7103 | **0.79997** |
| M1′ (φ-row) | 0.6148 | **0.66900** |
| L_f(wp) | 1.6032 | **1.82795** |
| L_d(wp) | 0.6421 | 0.6386 |
| sup\|f0\| (zero interior trace) = M0′ + max(1.4142 M0′, 0.3990 L_f) | 1.715 | **1.931** |
| sup\|φ0\| = M1′ + max(2 M1′, 0.24211 L_f) | 1.844 | **2.007** |
| C_τ ≈ sup\|f0\|(1 + O(R₀⁻¹)) + 0.1 | 1.8 | **2.04** |
| C_mv = (sup f0 + 0.94) e^{1.25} | 9.3 | **10.0** |
(The drift term 0.94 is carried over from Re = 50. It is ν-dependent only through the drift b = O(1) and is not recomputed; this is flagged.)
The earlier "0.787 / 0.661" from agrp_f0off are the x ≥ R₀ **free** (wp) sups. The worst-case zero-trace values above include u_c.
Caveat, as at Re = 50: "zero interior trace" is the tabulated case. With the real traces S_f^tr, L_f^tr the Poisson terms add
1.4142 S_f^tr, etc. These trace inputs are still interior certificate outputs (unchanged status).

## 2. (A-i) tail-lemma margin with the similarity cost p
Base margin 0.04η_b² + 0.4 (from 1 − 2νβ = 0.2 and βν = 0.4). Deficit transport: 5.00 η e^{−η²/4}.
M[f₀]k1 coefficient: 0.0707·(1.931 + 2.007 + 2.041) = **0.423** (0.0707 = e^{−τ₀/2} = R₀^{−1/2}, independent of ν).
η_b = √((1+4δ)/δ′) = 5.48 was a *choice* (δ = 0.05). Increasing η_b raises the margin but costs e^{0.2η_b²} at the boundary |η| = η_b.

| η_b | base | p = 1: m | M-factor | p = ½: m | M-factor | boundary factor e^{0.2η_b²} |
|---|---|---|---|---|---|---|
| 5.48 | 1.601 | 0.163 | 6.13 | 0.663 | 1.53 | 406 |
| 6.0 | 1.84 | 0.414 | 2.44 | 0.914 | 1.13 | 1.34e3 |
| **6.5** | 2.09 | **0.666** | **1.53** | 1.166 | 0.90 | 4.68e3 |
| 7.0 | 2.36 | 0.937 | 1.10 | 1.437 | 0.75 | 1.80e4 |

M-factor = ((1−e^{−2m})/(2m))^{½}/(1−e^{−m}). The binding case is p = 1 (the lemma is written on physical vorticity: φ = xν^{½}ω).
**Result:** m > 0 for every row. The lemma survives at Re = 65 with p paid.
**Recommended choice: η_b = 6.5**, giving m = 0.666 and M-factor 1.53. The boundary constant 4.7e3·C_mv(10.0) multiplies only the
first-level core sup. In the skew-kill zone (31.6 ≤ |η| ≲ 70) this is still dominated by e^{−150}, so the choice is harmless there.
The skew-kill check needs 0.2η² ≫ η_c²/4 − a(η−η_c) + log(M): at η_c = 31.6, the extra log(4.7e3·10) ≈ 11 vs 150 is negligible.
**Γ₁ = 2.4103 (arb, 195) stands**, since the tail lemma only needs m > 0 and a finite M-factor. The M-factor enters the capped-space
bound on the tail component, not Γ₁'s formula, and r8c's C3 chain does not hard-code an M-factor (checked: no 0.88/2.72 or M-factor term in agrp_r8c.py). Status: **(A-i) margin arithmetic CLOSED (IND on the §1 inputs + zero-trace case).**

## 3. Biot–Savart loop at Re = 65
agrp_r8b.py hard-codes the Re = 50 A-norm constants (n0 3.5021, m2 11.085, LkJ 4.226, a 0.533, C_L 1.3462). Replaced by the Re = 65
transferred r8c values: n0 3.718, n1 5.855, m2 12.442, a_g 0.5643, C_L~ 1.42005. LkJ is scaled by the Γ_g ratio 1.189 → 5.025
(**assumption; LkJ at Re = 65 not recomputed**). Gap g 0.9078 is kept (conservative vs 0.934).
Output: inner u 0.1284, inner v 0.3875, entrainment u 0.0143, entrainment v 0.1614 (per D); m3 = 34.39 D.
Referee-11 global-L2 patch (entrainment v × 1.26): **loop ≤ 0.6916 − 0.1614 + 0.2034 = 0.734 < 1**, inflation ≤ 3.76.
(Unpatched r8b at Re = 65 with the old constants: 0.580. The Re = 50 value was 0.80.) C_BS = 0.2706.

## 4. H4′ Gap 2: sup r^½|∇u₁| on r ≤ 100 (float, IND)
∇u₁ is taken from PS1 via ke_resolvent.fields, Cartesian u, FD2 in ξ, spectral in θ, and the Frobenius norm over the Re/Im parts.
| grid | sup r^½\|∇u₁\| (at r = 7.2, θ = 0) | sup r^½\|u₁\| | sup r^½\|ω₁\| |
|---|---|---|---|
| N96 | 0.6240 | 0.778 | 0.8867 |
| N192 | 0.6467 | 0.839 | 0.8867 |
| N384 | 0.6523 | 0.861 | 0.8870 |
**sup r^½|∇u₁| ≈ 0.65** (Richardson ≈ 0.654). The maximum is in the near wake (r ≈ 7), which is resolved. Check: |∇u| ≥ |ω|/√2 = 0.627 ✓.
The far-wake values (r = 60: 0.14 → 0.31 → 0.38) are **not grid-converged**. They stay below the near-wake maximum on all grids,
but this is IND only. Also r^½|u₁| creeps up with N (0.78 → 0.86); use 0.87 as the working value.
Beyond r = 100 this is not covered: the Oseen tail rate (r^½|∇u| ~ r^{-½} decay off-axis, O(1)·ν^{-½} derivative on-axis in the
wake) must come from the group-A sups. **Gap 2: number supplied on r ≤ 100 (IND); the r > 100 tail is still open.**

## Referee 198 (supersedes the text above where they conflict)
- ν = 2/65: ACCEPTED. §1 f0/φ0: ACCEPTED_WITH_NOTES (M1′ is the correct φ-row input; zero-trace case only).
- C_τ, C_mv: ACCEPTED_WITH_NOTES. The drift term 0.94 must be recomputed at Re = 65.
- §2: arithmetic ACCEPTED; p = 1 binding; **η_b = 6.5 recommendation REJECTED**. b0 carries e^{0.2η_b²}·C_mv·M-factor, and that product is
  smallest at η_b = 5.48 (2.5e3, against 7.2e3 at 6.5). **Keep η_b = 5.48: m = 0.163, M-factor 6.13.** The skew-kill upper end is |η| ≲ 57
  (not 70). The off-wake rate 5.6 has not been recomputed. **(A-i): margin positive; constants OPEN (drift 0.94, off-wake rate, traces).**
- §3 loop 0.734: ACCEPTED_WITH_NOTES. Gap at Re = 65 is 0.925–0.946 (0.9078 conservative). It is conditional on LkJ at Re = 65 and on the 1.26 factor.
- §4: ACCEPTED_WITH_NOTES. Working value **0.66** (IND, r ≤ 100). The far-wake values are unconverged and rising, and r > 100 is open. **Gap 2 OPEN.**

# 29 — arb certificates: wall constant c₁ (25 §1) and interior constants (20 §7)

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-27g). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. §1 h ≥ 10 tail: the bound 2^{7/4}(h+2)²h^{−15/4} = 0.0861 is mis-derived (|N| ≤ 2(r²+1), not (r+1)²). Correct: c₁ ≤ 2^{11/4}(h²+2h+2)h^{−15/4} = **0.292** at h = 10, decreasing. < 2.21, so **sup c₁ ≤ 2.21195 and c_P ≤ 3.2659 are unchanged** (C-R stands).
> 2. §0/§3 OPEN rows: see 53_HOUSEKEEPING §1 for the D-integral sandbox results and scripts/p29_oseen_pod.sh for the Oseen runs. Note box 0 is NOT the worst x₀-box for J1/CBS (box 1 gives J1 ≤ 6.941, CBS ≤ 10.764).
> 3. The §0 D-row values (J1 ≤ 6.84, CBS ≤ 10.36, and 6.941/10.764 above) came from a NaN in the W lower bound (fallback W ≥ 1; valid but loose). With the fix (53 §1.2) box 0 gives J1 ≤ 1.308, CBS ≤ 1.900. Superseded; see 53 §1.3.

ν = 2/65, α = ¾, Ω ∈ [0.42, 0.52]. python-flint 0.9.0 (arb). Each sandbox run took at most 60 s. The labels mean:
- **C-R** (COMPUTED-RIGOROUS): a completed arb run whose log is saved in cert/.
- **OPEN**: a pod command is given below.

## 0. Verdict

| item | arb bound | float | label |
|---|---|---|---|
| sup_{r>1} c₁(r) | **≤ 2.21195** | 2.2087 (half-plane), 2.034 (r−1 ≥ 1e-4) | **C-R** |
| c_P = (1+(c₁/α)^{8/5})^{5/8} | **≤ 3.2659** (the value 3.27 stands) | 3.27 | C-R |
| wall-strip factor 2c_P (20 §4.4) | ≤ 6.532 | 6.54 | C-R |
| N_j(ℓ,p), k ∈ {1,2,4,26,100}, Ω = 0.42 | table §2.1 | — | C-R |
| Oseen masses, k = 26, Ω = 0.42 | mass ≤ 4.147, grad ≤ 4.068, W-mass ≤ 5.855 / 6.503†, W²-mass ≤ 12.77 / 18.96† | 3.785 / 3.382 / 4.504 / 5.451 | C-R (loose tail) |
| Oseen masses k ∈ {60,100,300,600}, Ω = 0.52 | — | — | OPEN |
| D-integrals J1, CBS, J2, J2b, IW, IW1 (Ω-free) | only box 0 of 1536 was run (J1 ≤ 6.84, CBS ≤ 10.36 near the wall) | 20 §7 | OPEN |

† These are the grad column, W and W² weights. Full rows are in §2.2.

## 1. c₁(r) sweep (cert/c1_arb.py)

**Definition.** c₁(r) = (r−1)^{1/4}∫|∂_rP_r(t)||e^{it}−1|^{3/4}dt, with h = r−1.

**Cover.** The h-axis is split into 529 boxes:
- the box [0, 1e-12];
- geometric boxes with ratio 1.1 up to 1e-3;
- geometric boxes with ratio 1.03 up to h = 10.

**No separate Lipschitz constant is needed.** On each box the integrand is enclosed in arb, jointly over the h-box and each v- or t-cell. So the upper Riemann sum of these enclosures bounds sup_{h∈box} c₁ directly. This is the per-interval derivative bound in its strongest (inclusion) form.

**Splits and tails inside each box.**
- The integral is split at u = |e^{it}−1| = 1.
- Part 1 is written in v = u/h on the range [0, 400]. For v > 400 it uses the analytic tail (2/π)((r²+1)/2r²)[4(V₁^{-1/4} − h^{1/4}) + (4c/7)h^{1/4}], with c = 2/√3 − 1.
- For h ≥ 10: c₁ ≤ 2^{7/4}(h+2)²h^{-15/4}. This bound is decreasing in h, and equals 0.0861 at h = 10. **[RC-28: correct tail 2^{11/4}(h²+2h+2)h^{−15/4} = 0.292; sup unchanged]**

**Result.**
- Boxes 0–259: sup ≤ 2.2119404, attained in h ∈ [0, 1e-12].
- Boxes 260–528: sup ≤ 1.78259.
- The h ≥ 10 tail is ≤ 0.0862.
- Hence **sup c₁ ≤ 2.21195** and **c_P ≤ 3.26584**.

The float value 2.2087 is the h → 0 half-plane limit. The arb excess of 0.003 comes from the width of the first box.

Logs: cert/c1_arb_A.log, cert/c1_arb_B.log.

## 2. Interior constants (cert/int_inv_arb.py)

### Worst Ω endpoint

**Ω = 0.42.**
- N_j(ℓ,p) = ∫|K_j(e^{iπ/4}s)| s W_b(ℓs)^p ds increases with ℓ = √(ν/(kΩ)), because W_b is increasing. So it is largest at the smallest Ω.
- The D-integrals do not depend on Ω.
- For the Oseen masses at fixed k, float values at Ω = 0.42 are the largest seen. That is INDICATIVE only; a pod run at 0.52 is listed below.

### 2.1 N integrals (C-R)

Method:
- K_j is evaluated on complex balls: value plus radius times sup|K_j′|.
- For small s it uses |K_j(e^{iπ/4}s)| ≤ K_j(s/√2).
- For s > 80 it uses an exponential tail.

Log: cert/int_inv_arb_N042.log. Unweighted values: N₀ ≤ 1.74995 and N₁ ≤ 2.40997.

| k | ℓ | N0W | N1W | N0W² | N1W² |
|---|---|---|---|---|---|
| 1 | 0.2707 | 3.27662 | 4.18991 | 7.11807 | 8.55341 |
| 2 | 0.1914 | 2.83440 | 3.67424 | 5.08631 | 6.24142 |
| 4 | 0.1353 | 2.52018 | 3.30783 | 3.87937 | 4.86291 |
| 26 | 0.0531 | 2.05512 | 2.76559 | 2.45296 | 3.22459 |
| 100 | 0.0271 | 1.90632 | 2.59216 | 2.08709 | 2.80156 |

### 2.2 Oseen masses, k = 26, Ω = 0.42 (C-R)

**Method.**
- Polar boxes: K₀ and K₁ on complex balls (evaluated at 256-bit precision), and the exponent x₁/2ν in interval arithmetic.
- Small ρ < 10⁻³ℓ: closed-form ∫xK.
- Tail ρ ≥ L: the bound √(π/2x)e^{-x}, with W² ≤ 3ρ². Valid for g = Re κ − 1/2ν = 2.54 > 3.5/L.

**Script change.** An optional 6th argument now sets the tail start L. The script asserts g − 3.5/L > 0.

**Chunk sums.** Chunks: [0,1], [1,1.5], [1.5,2.2], [2.2,2.5], [2.5,2.8], and the tail from 2.8. Logs: cert/o26_{0,1,1.5,2.2,2.5,tail}.log. Each entry below adds 3e-4 for the rounding of the printed values.

| weight | kΩ∫\|g\| (arb) | float | √(νkΩ)∫\|∇g\| (arb) | float |
|---|---|---|---|---|
| 1 | ≤ 4.147 | 3.785 | ≤ 4.068 | 3.382 |
| W | ≤ 5.855 | 4.504 | ≤ 6.503 | 3.881 |
| W² | ≤ 12.77 | 5.451 | ≤ 18.96 | 4.524 |

The looseness in the W and W² rows comes almost entirely from the crude tail starting at ρ = 2.8 (for W², it is 7.05 of the 12.77). The chunk from 2.8 to 4 is slow: acb K at |z| ≈ 50 costs about 0.15 s per radial step. Running it in full (pod command below) tightens these values to about float + 0.3.

## 3. Pod commands (OPEN items)

```
cd /root/cyl/prod/final_proof/cert
# (i) k=26 W/W^2 tightening: rho in [2.8,4] + tail from 4
for r in "2.8 3.2" "3.2 3.6" "3.6 inf"; do python3 -u int_inv_arb.py OS 0.42 26 $r 4; done > o26_outer.log
# (ii) Oseen masses at the other k and at both Omega endpoints (full radial range, default L)
for O in 0.42 0.52; do for k in 26 60 100 300 600; do python3 -u int_inv_arb.py OS $O $k 0 inf; done; done > os_arb_full.log
# (iii) D-integrals, 1536 x0-boxes (about 1 s each): 8 parallel chunks, take the max over the logs
for i in 0 1 2 3 4 5 6 7; do python3 -u int_inv_arb.py D $((i*192)) $(((i+1)*192)) > D_arb_$i.log & done; wait
```

## 4. Referee notes
- **Rounding of printed values.** The arb values in §2.2 were printed to 5 significant digits with radius=False, and were then summed. The 3e-4 slack covers the rounding error: at most 6 terms × 5e-5.
- **c₁ box at h = 0.** On [0, 1e-12] the cutoff 1/h is infinite. The loop runs to V₁ = 400, and the analytic tail covers (V₁, ∞) with h_lo^{1/4} = 0. The bound stays valid.
- **D-integrals.** The script uses W ≥ 1 and drops cells that lie outside 1 ≤ |x| ≤ R. It uses one-sided enclosures. The sup over x₀ comes from the x₀-box enclosure itself, so no Lipschitz-in-x₀ bound is needed.

## Addendum v28 (2026-09-29): Oseen masses CERTIFIED (p29 closed)
Pod /workspace/p29, p29fix_bessel.py (Hankel K_n for |z|>=ZA with DLMF 10.40.10 remainder; FIX_ZA=50 for the Ω=0.52,k=100,[0,1] chunk and all first-run chunks; OS_PREC=256), outward-rounded upper bounds (marker P29FIX_UPPER=v27), merged by p29fix_merge.py v28 (chunks past L clipped; run_OS integrates to min(rhi,L), tail from L added once). All full families OK:
| Ω | k | L | 1: mass / grad | W: mass / grad | W2: mass / grad |
|---|---|---|---|---|---|
| 0.42 | 26 | 25.71 | 3.957 / 3.6856 | 4.7224 / 4.2439 | 5.7329 / 4.9643 |
| 0.42 | 60 | 9.44 | 2.611 / 3.0263 | 2.8309 / 3.2383 | 3.0808 / 3.4769 |
| 0.42 | 100 | 5.88 | 2.2592 / 2.8283 | 2.3907 / 2.9687 | 2.5345 / 3.1215 |
| 0.42 | 300 | 2.59 | 1.9395 / 2.6316 | 2.0008 / 2.7037 | 2.0652 / 2.7794 |
| 0.42 | 600 | 1.67 | 1.8635 / 2.5805 | 1.9055 / 2.6309 | 1.9491 / 2.6831 |
| 0.52 | 26 | 19.27 | 3.4716 / 3.4614 | 3.9982 / 3.8788 | 4.6567 / 4.3908 |
| 0.52 | 60 | 7.67 | 2.4378 / 2.9307 | 2.612 / 3.107 | 2.8062 / 3.3021 |
| 0.52 | 100 | 4.93 | 2.1638 / 2.7716 | 2.274 / 2.8929 | 2.3932 / 3.0236 |
| 0.52 | 300 | 2.26 | 1.9102 / 2.6122 | 1.9645 / 2.6766 | 2.0213 / 2.7439 |
| 0.52 | 600 | 1.47 | 1.8488 / 2.5703 | 1.8864 / 2.6156 | 1.9254 / 2.6624 |
Partial family o26_outer (Ω=0.42,k=26,L=4 from ρ=2.8): 1: 0.017465/0.030369, W: 0.11919/0.22766, W2: 0.91225/1.792 (by design partial).
Caveat: sums are bounds at the tabulated (Ω,k) nodes; covering intermediate Ω/k uses §2's endpoint/monotonicity argument (Ω=0.42 worst endpoint); true Ω≈0.4365 lies in [0.42,0.52]. Referees: "2026-09-29 — p29 merge clipping + ZA".

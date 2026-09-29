# wamp_BOUND: the k>=1 exterior source S_{k,m} at r = R

Item: wake-amp-at-R (prefix wamp). The work is mathematical. The only computation was a read of orbit_Re50_64x32_R100_K3.npy, a few seconds (script: scratchpad wamp_read.py, reproduced in §4). No .py file was modified. No MORNING_RUNS entry is proposed.

Notation follows wrow_ROWS.md: nu = 0.04, lam = 12.5, R = 100, beta = lam R = 1250, Om = 0.38249, mu_k = sqrt(lam^2 + 2 i lam k Om), c = cos th.
Also:
- delta_k := Re mu_k - lam.
- nu_m := |m| - 1/2.
- omega_R := omega^ext_k(R, .).

Values [computed, exact to the digits shown]:

| k | delta_k | \|mu_k - lam\| | 1 + 1/(2 R delta_k) |
|---|---|---|---|
| 1 | 0.005850 | 0.3824 | 1.855 |
| 2 | 0.02330 | 0.7639 | 1.215 |
| 3 | 0.05212 | 1.1439 | 1.096 |

## 1. Splitting S into a phase-resolved main term and a Bessel remainder

Start from the exact exterior solution omega^ext = e^{lam rho c} phi, where phi solves (Lap - mu_k^2) phi = 0 and decays. So
phi(rho, th) = Σ_n phi_n [K_n(mu rho)/K_n(mu R)] e^{inth}, with phi_n = [e^{-beta c} omega_R]^_n.
Write K_n(mu rho)/K_n(mu R) = (R/rho)^{1/2} e^{-mu(rho-R)} (1 + eta_n(rho)).

**Main term.** Replace the ratio by its leading factor. The n-sum then resums exactly, because Σ_l I_l(lam rho) e^{il th} = e^{lam rho c} (finite sum, so the interchange is legitimate). This gives
  M_{k,m} := (1/2pi) ∫ omega_R(th) e^{-im th} G_m(th) dth,
  G_m(th) := ∫_R^∞ (R/rho)^{nu_m} e^{-(mu - lam c)(rho - R)} drho,
and S_{k,m}/R = M_{k,m} + E_{k,m}.

### Lemma 1 (main term) [PROVED]
Put a(th) := Re(mu - lam c) = delta_k + lam(1-c) >= delta_k > 0. Integrate by parts once, with f = (R/rho)^{nu_m} and |f'| <= |nu_m|/R on rho >= R, valid for every m including m = 0, where nu = -1/2. Then

  |G_m(th)| <= (1 + |nu_m|/(R a(th))) / |mu - lam c|,

and |mu - lam c| >= |mu - lam|, because the modulus increases in 1 - c. Hence

  |M_{k,m}| <= (1 + |nu_m|/(R delta_k)) / |mu_k - lam| · ||omega_R||_{L1(dth/2pi)}.

For m = 0, ±1 the prefactor is 1.855/0.3824 = 4.85 at k = 1, 1.59 at k = 2 and 0.958 at k = 3.
This keeps the wake oscillation e^{-ik Om x}. It is sharp in form: on the axis, G_m = 1/(mu - lam) + O(1/(R delta |mu - lam|)).
This is the rigorous version of the heuristic |S_k| ~ R A/(k Om): note |mu_1 - lam| = 0.3824 ≈ Om.

### Lemma 2 (Bessel integrals, crude but explicit) [PROVED]
(a) For integer l and real x > 0: |I_l(x)| <= I_0(x) <= sqrt(pi/8) x^{-1/2} e^x = 0.6267 x^{-1/2} e^x.
Proof: I_0 = (1/pi)∫_0^pi e^{x cos t} dt. Use cos t <= 1 - 2t^2/pi^2 on [0, pi] and extend the Gaussian integral to infinity.

(b) For Re z > 0: |K_n(z rho)| <= K_n(Re z · rho), from the integral K_n(z) = ∫_0^∞ e^{-z cosh t} cosh nt dt.

(c) Olver, DLMF 10.40(iii), one term, with |ph z| <= pi/2:
  K_n(z) = sqrt(pi/2z) e^{-z} (1 + r_n(z)), |r_n(z)| <= eps_n(|z|) := (pi |n^2 - 1/4| / (2|z|)) exp(pi |n^2 - 1/4| / (2|z|)).
So |eta_n(rho)| <= (eps_n(|mu|rho) + eps_n(|mu|R)) / (1 - eps_n(|mu|R)) <= 2 eps_n/(1 - eps_n), with eps_n := eps_n(|mu|R).
At |mu| R ≈ 1250 this is eps_n ≈ 1.26e-3 n^2 (to 1% for n <= 20).

(d) Hence, for all m:
  R^{|m|-1} ∫_R^∞ rho^{1-|m|} |I_{m-n}(lam rho)| · |K_n(mu rho)/K_n(mu R)| drho
    <= 0.6267 beta^{-1/2} e^beta · ((1 + eps_n)/(1 - eps_n)) · ∫_R^∞ (R/rho)^{|m|} e^{-delta_k(rho - R)} drho
    <= 0.01773 e^beta (1 + eps_n) / ((1 - eps_n) delta_k).

The factor e^beta is exactly cancelled by |phi_n| = e^{-beta} w_n, where w_n := |[e^{beta(1-c)} omega_R]^_n|.

(e) Remainder:
  |E_{k,m}| <= (0.01773/delta_k) Σ_n w_n · 2 eps_n/(1 - eps_n).
The same computation without the eta split gives a phase-blind total bound:
  |S_{k,m}/R| <= (0.01773/delta_k) Σ_n w_n (1 + eps_n)/(1 - eps_n).
At k = 1 this carries 1/delta_1 = 171 in place of 1/|mu - lam| = 2.6, so it is about 65x worse than Lemma 1. Use it only for the small remainder.

**Caveat on (e).** It needs the Fourier l1 norm of the WEIGHTED trace e^{beta(1-c)} omega_R = e^beta phi_R. For the true solution this is the natural smooth quantity. For grid data it is useless: upstream round-off is multiplied by up to e^{2500} (§3: already e^{33} at th = 0.64). So the remainder must be controlled in the phi-representation, i.e. the NK unknown at r = R must be phi_R, not omega_R. A physical-space bound of E is open. The leading correction is multiplication by (4n^2 - 1)(1/R - 1/rho)/(8 mu), which in th-space is a second derivative of e^{-beta c} omega_R. On a Gaussian wake of width beta^{-1/2}, n^2 ~ beta, so ESTIMATE: |E|/|M| ~ beta/(8|mu|R) ≈ 0.1.

## 2. Consequence for the rows
The exact k >= 1 psi row reads (R d_r + |m|) psi_{k,m} = S_{k,m}; omann uses 0.
In psi-row scaling (divided by R), the dropped quantity is S/R = M + E. By Lemma 1:

  |S_{k,m}/R| <~ 4.85 ||omega_{1,R}||_{L1}   (k = 1, |m| <= 1; plus E).

## 3. The old orbit's omega trace [MEASURED from the .npy; exact grid values]

Trace at i = Nr-1 (r = 100). L1 uses the trapezoid rule in phi with dth = g'(phi) dphi, where a = 0.75.

| k | max\|omega_k\| on r=100 | L1(dth/2pi) | max\|omega_k\| at r=18.6 / 38.7 / 80.3 | Lemma-1 main-term bound on S/R |
|---|---|---|---|---|
| 0 | 8.8e-2 (at th = 0.26) | 1.45e-2 | 0.28 / 0.13 / 0.10 | — (Oseenlet model) |
| 1 | 1.6e-6 | 1.14e-7 | 0.18 / 5.4e-2 / 2.7e-5 | 5.5e-7 |
| 2 | 1.5e-12 | 1.9e-13 | 2.3e-2 / 5.9e-4 / 3.2e-11 | 3.0e-13 |
| 3 | 4.7e-13 | 2.6e-14 | 3.5e-3 / 8.5e-6 / 4.9e-12 | 2.5e-14 |

For comparison, max|psi_1| at r = 100 is 2.5e-3, so |m| psi/R ~ 2.5e-5.

**Reading.** Taken at face value, the FD orbit's S_1/R <~ 5.5e-7 (main term). That is below the reported omann-row residual 1.26e-3, so dropping S would look harmless. But the trace itself is not physical.
- Between r = 38.7 and r = 80.3 the k = 1 vorticity falls by 2000x.
- The exact time-harmonic Oseen wake decays only like e^{-delta_1 x} x^{-1/2}. That is a factor of about 0.79 · 0.69 ≈ 0.55 over the same interval.
- Two resolution checks point the same way:
  - At r = R the log-radial spacing is h r ≈ 7.3, against a k = 1 wavelength 2 pi/Om = 16.4, i.e. about 2 points per wavelength.
  - Near th = 0 the wake-mapped spacing is about (1 - a) · 2pi/32 = 0.049, against a wake half-width (2/beta)^{1/2} = 0.040.
- Also, the k = 0 trace peaks at th = 0.26, not inside |th| < 0.06.
- So the k >= 1 wake between r ≈ 40 and 100 is killed by numerical damping. The measured trace is an artefact.

**Physical ESTIMATE of S_1.** Continue the r = 18.6 amplitude 0.18 with the Oseen law:
- amplitude at R: A_1(R) ≈ 0.18 · e^{-delta_1 · 81} · (18.6/100)^{1/2} ≈ 5e-2;
- Gaussian width: L1 ≈ A_1/sqrt(2 pi beta) ≈ 5.6e-4;
- Lemma 1: S_1/R ≈ 2.7e-3 (up to the ~10% remainder).
This is 100x the |m|psi/R row scale and 2x the reported omann residual. [ESTIMATE: the amplitude transport and the x^{-1/2} law are not proved.]

## 4. Verdict
- **Z level: fatal.** The map omega_R -> S/R is a bounded functional of size 4.85 (L1 -> row) at k = 1. It is missing from DF_N. This confirms wrow's conclusion that the exact rows must be in DF_N.
- **At R = 100 for the old orbit: also fatal, but for a deeper reason.**
  - The orbit's k >= 1 trace at R is 4 to 5 orders of magnitude below the physical wake, because the grid damps it.
  - So S_k ≈ 0 is self-consistent with a wrong orbit. It is not a small defect of a right orbit.
  - Any Y-bound evaluated with exact rows on this orbit will see O(1) relative residual in the k = 1 far field. [ESTIMATE, not measured.]
  - Dropping S_1 alone would cost ≈ 2.7e-3 in the psi row [ESTIMATE], already above the 1.26e-3 target.
- **Remedy (structural).**
  - Carry phi_R (the e^{-beta c}-conjugated trace) as the boundary unknown.
  - Add M_{k,m} (Lemma 1 kernel G_m, explicit) to the psi row.
  - Bound E by Lemma 2(e) in the phi-norm.
  - Resolve the k >= 1 wake radially: at least 8 to 10 points per 16.4 at r ~ R, so h <~ 0.02 at R = 100, i.e. Nr >~ 230 in log-radial. This is a grid statement, not a run proposal.

Verified: Lemmas 1 and 2 (elementary, with DLMF 10.40(iii) cited), the delta_k and |mu_k - lam| values, and the grid trace values.
Estimated: the physical A_1(R), S_1/R ≈ 2.7e-3, |E|/|M| ~ 0.1, and the O(1) exact-row residual of the old orbit.
Open: a physical-space bound on E; a rigorous amplitude transport from the interior to R.

Read script (a few seconds): load the .npy, n = 2048, omega_k = x[2nk+n : 2n(k+1)].reshape(64,32), trace = row 63, th = phi - 0.75 sin phi, weights (1 - 0.75 cos phi)/32.

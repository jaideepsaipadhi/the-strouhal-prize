# 506: exactness of the Y quadrature

## Angle and time: exact
ū is band-limited: gal and the truncated lift have |m| ≤ 128, and |k| ≤ K = 10. So r_ω = ∂tω + u·∇ω − νΔω is a trigonometric polynomial in (t, θ) with |k| ≤ 20 and |m| ≤ 256. Its "tails" (10 < |k| ≤ 20 and 128 < |m| ≤ 256) are a finite set of modes, and discrete Parseval computes them exactly once the sampling is alias-free:
- time: NTT > 4K = 40;
- angle: NTH > 4M = 512.

The 503 run (NTT 64, NTH 768) satisfies both. **yest's default NTH = 384 aliases and must not be used.**

So the m-tail and k-tail numbers are exact norms of exact modes, not estimates. What is not yet rigorous for them is the dual-norm weight, not the size.

## Radius: not exact
Elements r ∈ [10, 16] on Lz12m/ck3 (NTH 768, NTT 44):

| element | NG 4 | NG 12 | NG 24 |
|---|---|---|---|
| [10, 12] | 4.3e-4 | 6.9e-4 | 4.4e-4 |
| [12, 14] | 7.7e-4 | 1.17e-3 | 1.23e-3 |
| [14, 16] | 4.2e-4 | 3.9e-4 | 4.4e-4 |
| radial Y, r < 16 | 4.75e-6 | 6.32e-6 | 6.18e-6 |

- Element norms do not converge monotonically in NG. The integrand is not a smooth per-element function: gal is polynomial per element, but the lift comes from a tabulated interpolant (liftlib) with its own knots inside elements.
- The radial Y sum moves about 30% from NG 4 to NG ≥ 12. **Doc 503's 8.2e-6 should be read as about 1e-5.**
- Making this rigorous requires the exact Biot–Savart lift (or a lift that is a polynomial per gal element times known 1/r powers). Then r³·r_ω is a polynomial per element and Gauss quadrature with enough points is exact. This is the "exact lift" item on the ledger, now shown to be needed for the quadrature too, not just for rigour.

## Cause: the lift's derivative channels are inconsistent
- **Table vs itself:** liftlib's default interpolator interpolates ψ_L, ∂rψ_L, ∂r²ψ_L and ∂r³ψ_L as four separate channels. Against centred differences of the channel below, the table is off by 1e-7 (d1), 2e-7 (d2) and 5e-5 (d3), with |∂r³ψ_L| ~ 1e-3–6e-3.
- **Three representations disagree:** table, septic Hermite and per-element degree-10 polynomial agree on ψ_L to 1e-8, but differ by 1e-5–3e-5 in ∂r²ψ_L and by 3e-4–1e-3 in ∂r³ψ_L. So the third radial derivative, which feeds ∇ω_L in r_ω, is undetermined at the 10–100% level. The worst disagreement is r∈[12,14], the element whose residual did not converge in NG.
- **Fix:** the lift need not be accurate, only smooth and consistent, since gal corrects it. liftlib now has `LIFT_POLY=<element edges>`: ψ_L is projected per gal element (degree LIFT_PDEG=10) and every channel is an exact derivative of that polynomial (consistency 1e-11).
- **New gal table:** /tmp/lift12p_z9_m128_poly.npz (same rq; differs from the old table by 1e-8 / 5e-7 / 3e-5 / 7e-4 in channels 0–3, and by 7.5e-6 in PT).
- **Re-solve blocked on memory:** gal_newton from Lz12m/ck3 with the poly table is killed during preconditioner assembly at 6.3 GB, even with f32, k0 in f32 and GAL_PC_MMAP. The assembly peak happens before anything spills to disk. The Lz12m run itself was made in a session with more memory available. gal_pc now has GAL_PC_TRUST_MMAP=1 to skip the (stale) memory model when factors are file-backed, but the assembly transient still has to come down: build and spill one k-block at a time.

## Re-solve with the polynomial lift: Ω is not stable under the lift's representation
- **Assembly:** works with GAL_PC_BLOCKTRI=1 (dense block-tridiagonal build): f32, 6.15e8 nnz, 272 s, peak 5.9 GB.
- **First polynomial lift (independent per-element LSQ):** derivative jumps at element edges (the max change sat exactly at r=12.00). Replaced by a C³-constrained fit: values and d1–d3 at both ends pinned to the septic interpolant, LSQ for the rest. Edge jumps 1e-11, channel consistency 1e-11. Versus the old table at gal's rq: 5e-6 / 2e-5 / 7e-5 / 1e-3 in channels 0–3.
- **Newton from Lz12m/ck3 with the C³ polynomial lift:**

| it | \|R\| | Ω | Cd | note |
|---|---|---|---|---|
| 0 | 2.7 | 0.3831331 | 1.405195 | |
| 1 | 0.23 | 0.3816395 | 1.404702 | |
| 2 | 0.14 | 0.3794133 | 1.398967 | λ=0.5; GMRES stalls near 2–3e-2, so the forcing floor was relaxed to 5e-2 |

  Stopped after it 2.
- **Reading:** a lift change of ~5e-6 in ψ_L, but 1e-3 in ∂r³ψ_L at sub-element scale (~0.17, comparable to the 0.1 table spacing), moves Ω by ≥ 1% and Newton leaves the quadratic regime.
  - Either the old orbit's Ω depended on sub-element lift structure that gal cannot represent (then Ω = 0.38313 was not converged with respect to the lift, and the 2.5e-5 "refinement stability" was stability with a fixed lift), or the polynomial lift is wrong somewhere in a way the channel checks did not catch.
  - Discriminating test: a third lift representation (e.g. septic-at-rq, LIFT_SEPTIC=1, same knots) and see whether Ω follows.

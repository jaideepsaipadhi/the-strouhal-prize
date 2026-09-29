# t1w_BOUND.md: a-priori bound for T_1 = sum_{m!=0} |m| sup_x |grad u_m|
Worker: T1-wall-gradient-bound (prefix t1w). Mathematics only. No runs. No MORNING_RUNS entry.
Tags: [P] proved, [E] estimate, [O] open. Notation as in scomm_LEMMA.md / ccn_NORMS.md: Omega_R = {1 < r < R},
vbar = U + sum_{m!=0} u_m e^{imOm t}, u_m = grad^perp psi_m, omega_m = Lap psi_m (project sign), G_m = sup_x |grad u_m|_op,
T_1 = sum_{m!=0} |m| G_m, and u_{-m} = conj(u_m), so T_1 = 2 sum_{m>=1} m G_m.

## 1. Pointwise polar identity (valid up to the wall, no elliptic constant)  [P]
In the orthonormal polar frame (e_r, e_theta), grad u has the entries
  (rr) d_r u_r,  (r theta) (1/r) d_th u_r - u_th/r,  (theta r) d_r u_th,  (theta theta) (1/r) d_th u_th + u_r/r.
Set a := (1/r)d_th u_th + u_r/r and b := (1/r)d_th u_r - u_th/r. Then div u = 0 gives d_r u_r = -a, and
omega = (1/r)d_r(r u_th) - (1/r)d_th u_r gives d_r u_th = omega + b. Hence
  grad u = [[-a, b], [b, a]] + [[0, 0], [omega, 0]].
The first matrix is symmetric and trace-free, with op norm sqrt(a^2+b^2). Since u^cart = R_th u^pol,
  d_th u^cart = R_th (d_th u^pol + J u^pol) = R_th (r b, r a),   so   sqrt(a^2+b^2) = |d_th u^cart| / r   (exact).
Here d_th = x d_y - y d_x is the rotation generator. Therefore, pointwise for every x in Omega_R (r >= 1):
  (W1)  |grad u(x)|_op <= |omega(x)| + |d_th u(x)| / r,
where d_th u is the Cartesian angular derivative. On the wall r=1, no-slip gives u = d_th u = 0, so (W1) is an equality
|grad u| = |omega|. This agrees with NIGHT_LOG wall-term-vorticity: at the wall the only surviving entry is the wall
vorticity. The inequality is linear, so it applies to each complex harmonic u_m (the op norm is taken on C^2).
Also d_th u = grad^perp(d_th psi) + J u (the commutator of the rotation generator with grad^perp), so
  (W2)  |d_th u_m| <= |v_m| + |u_m|,   v_m := grad^perp(d_th psi_m)   (velocity of the angularly differentiated stream function).

## 2. The bound  [P, given the certified quantities]
Per harmonic, with Om_m := sup|omega_m|, U_m := sup|u_m|, Th_m := sup_x |d_th u_m(x)|/r(x) <= sup|v_m| + U_m:
  (G)   G_m <= Om_m + Th_m <= Om_m + V^th_m + U_m,      V^th_m := sup |v_m|  (r >= 1 is used).
Hence
  (T1)  T_1 <= 2 sum_{m=1}^{N} m (Om_m + Th_m) + Tail_N.
Tail. Suppose the certificate is posed in a time-weighted (Wiener/analytic) norm, ||w||_q := sup_m q^{-|m|} X(w_m), q < 1,
and X dominates Om + Th: Om_m + Th_m <= C_X q^{|m|} ||vbar - U||_q. Then (exact geometric sum)
  Tail_N = 2 C_X ||vbar-U||_q sum_{m>N} m q^m = 2 C_X ||vbar-U||_q q^{N+1} ((N+1) - N q) / (1-q)^2.
If the certificate is only in the l2-in-time (ccn Z) norm, no tail bound follows: T_1 needs l1 with weight |m|. [P: this
is a structural requirement, not an estimate.] The alternative is a time-regularity certificate
M_j := sup_{x,t} (|d_t^j omega| + |d_th d_t^j u|/r), for which integrating by parts in t gives Om_m + Th_m <= M_j/(|m|Om)^j.
With j = 3 (j = 2 would leave sum 1/m, which diverges): Tail_N <= 2 M_3 Om^{-3} sum_{m>N} m^{-2} <= 2 M_3 / (Om^3 N).

Interior alternative (no angular derivative, away from the wall)  [P]. For a ball B_rho(x) contained in Omega_R, split
psi = N + h, with N the Newtonian potential of the vorticity on the ball and h harmonic. Then D^2 N(x) is bounded by
L rho + |omega(x)|/2 (Gilbarg-Trudinger Lemma 4.2, with |D^2 Gamma(w)|_op = 1/(2 pi |w|^2)), |grad N| <= M rho on B, and
|D^2 h(x)|_op = |grad d_1 h(x)| <= (2/rho) sup_B |d_1 h|. Hence
  |grad u(x)| <= (5/2) M + L rho + 2 V / rho,   and with rho = sqrt(2V/L) <= dist(x, wall):  <= (5/2) M + 2 sqrt(2 V L),
where M = sup|omega|, L = sup|grad omega| and V = sup|u| over B. This covers dist(x,wall) >= sqrt(2V/L). The polar (W1)
still has to cover the wall layer, so this does not replace the angular norm near the wall. It is useful only if the
certified X (ASM sec. 9.1) carries grad omega but not d_th grad psi.

## 3. Norms the orbit enclosure must certify  [O until certified]
For each harmonic 1 <= m <= N (N = orbit bandwidth), and in a q-weighted tail norm:
  (i)   Om_m = sup_x |omega_m|. This is weaker than the ASM W^2|omega| weight, and r >= 1 gives it directly.
  (ii)  U_m = sup_x |u_m|. This is already needed for S_1.
  (iii) Th_m = sup_x |d_th u_m| / r, or else V^th_m = sup|grad^perp d_th psi_m|. This is the NEW requirement. It is the
        velocity of d_th psi_m, whose vorticity is d_th omega_m. Because the annulus and the no-slip wall are rotation
        invariant, d_th psi_m satisfies psi = d_n psi = 0 at r=1 with vorticity d_th omega_m. So an existing
        "vorticity -> velocity" sup bound (Biot-Savart / Lip-type bound of ASM) applies to it, except at r = R, where the
        Oseen DtN is NOT rotation invariant. Remedy: cut off at r <= R/2 and use the interior bound of sec. 2 for r > R/2.
        [O: the constant for the cutoff version is not written out.]
        In a theta-Fourier representation psi_m = sum_n psi_{m,n}(r) e^{i n th}, one has
        Th_m <= sum_n |n| sup_r |u[psi_{m,n} e^{in th}]|, which is computable exactly from an enclosure of the coefficients.
  (iv)  The decay parameter q (or M_3) for the tail.
Practical certification: G_m <= sup|grad ubar_m| + (Om + Th)-norm of the error ball r_m. The first term is an interval
evaluation of the numerical approximant, and the second is the embedding given by (G). No elliptic constant appears
anywhere in (G).

## 4. What is not given  [E/O]
- No numbers. The old FD orbit (K=3, Nr=64, Nt=32) is under-resolved at the wall (ccn 2.2: the true G >= 6.82 versus a
  grid value of 3.10), so any grid T_1 would be a lower bound [E]. A rough expectation is Om_1 ~ O(1) at the wall for the
  oscillating part (the wall shear oscillation is a fraction of the mean 6.8). This gives T_1 ~ 2-5, not the
  illustrative 1 of scomm sec. 3 [E, not computed]. With T_1 = 4, CLOSE becomes 11.2 + 22.2 < W, so W >= 34
  (arithmetic on the scomm illustration only).
- Remark (d) of scomm: if the ASM psi-omega norms replace Z, G_m must be replaced by the corresponding multiplier norm.
  (G) still bounds the pointwise gradient factor, but the weights must be recomputed [O].

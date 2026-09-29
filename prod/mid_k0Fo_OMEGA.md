# mid_k0Fo_OMEGA -- Omega-dependence of the mid_k0Fi bounds (item mid-k0Fi-omega, prefix mid_k0Fo_)
Math only. The float previews took under 1 s. One PROPOSED run is listed in MORNING_RUNS. Notation is as in mid_k0Fi_INTERVAL (k=+-1, nu=0.04, a=1/(2nu)=12.5, t=Y=|k|Omega/nu, |w|=sqrt(a^4+t^2)).

## Lemma P1 (closed forms, all PROVED)
b^2=(|w|+a^2)/2. Then delta=b-a=(b^2-a^2)/(b+a)=t^2/(4b^2(b+a)), kappa'^2=|beta-a|^2=2b*delta=t^2/(2b(b+a)), and |beta|^2=|w|.
Monotonicity in Omega>0:
- b, delta, kappa' and |beta| are increasing.
- kappa'/t = (2b(b+a))^{-1/2} is DECREASING, and |beta|/t^{1/2}=(|w|/t)^{1/2} is decreasing.
- Hence, for 0<O-<=O+: kappa'(O+)/kappa'(O-) <= O+/O-, and |beta|(O+)/|beta|(O-) <= (O+/O-)^{1/2} <= O+/O-.

## Lemma P2 (structure of the mid_k0Fi majorants, PROVED by inspecting every formula in mid_k0Fi_cert.py)
Omega enters every bound only through b, delta, kappa' and |beta| (Ang, N, the grids, Lemma S's d>=1 argument and Lemma T/E0 structure are Omega-free). Each of P_cell, Cs, Kt, tailP and S_up (al0, al1, al2) is a sum of monomials with nonnegative coefficients. In each monomial:
(i) the pieces that depend on b and delta are pref ~ b^{-1/2}, a/(2bu), c=1+1/(2bu), e^{-delta u} and 1/delta (tailP only). All of these are nonincreasing in b and in delta.
(ii) kappa' and |beta| appear to total degree <= 1.
Combining pieces by sums, products, min(U, B+A), and max over cells and brackets keeps this property.
The Lemma TA and Lemma S conditions (delta/2 > 1/(1+L)+1/(2+L) for L>700, and -a+2<0) only get easier as delta grows.

## Theorem (closed-form Omega inflation, PROVED)
Let Q be any of M1, C_grad(k=+-1) on L<6e4, tail B, tail A. For every Omega in [O-, O+] with O->0:
    Q(Omega) <= (O+/O-) * Q(O-),
where Q(O-) is the mid_k0Fi majorant evaluated at the point O-.
Proof: from Omega to O-, b and delta only decrease, which by P2(i) does not decrease Q. Replacing kappa'(Omega) and |beta|(Omega) by at most lambda=O+/O- times their O- values (Lemma P1, monotone in Omega) multiplies each degree-<=1 monomial by at most lambda (P2(ii)). QED.
Lipschitz form: Q(Omega) <= Q(O-)(1 + 2r/(Obar-r)) for Omega in [Obar-r, Obar+r].

## Numbers
FLOAT preview, NOT rigorous: 3000 cells and 300 brackets.
| Omega | M1 | C_grad(+-1) | tail B |
|---|---|---|---|
| 0.38249 | 343.04 | 404.03 | 3.961 |
| 0.380 | 345.10 | 405.60 | 3.985 |
Observed but NOT proved: all three decrease in Omega, with dlog M1/dOmega about -2.4 and dlog C_grad/dOmega about -0.4. So the lambda factor is pessimistic.
Budget: C_grad <= 467 needs lambda*Q(O-) <= 467. With O-=0.380 that means lambda <= 1.151, i.e. O+ <= 0.437. So any Omega enclosure inside [0.380, 0.437] gives C_grad(+-1) <= 405.6*O+/0.380. For O+=0.385 this is 410.9 (float preview value).
Caution: the direct iv-in-Omega copy is valid, but it is very loose from the dependency effect (3-bracket smoke test: 71389 vs about 2010 at a point). Use the Theorem instead, with a POINT run at O-.

## Status
- PROVED: P1, P2, Theorem (closed-form factor O+/O-).
- BUILT: mid_k0Fo_cert.py, a copy of mid_k0Fi_cert.py in which Omega is given by env OM_LO/OM_HI. Using OM_LO alone gives a point run; giving both makes Omega an iv interval.
- PROPOSED (MORNING_RUNS mid_k0Fo_cert): a point run at OM_LO=0.380, not run.
- Remains: the certified r_Omega (mid_kpin_PIN: Omega in [Obar-r, Obar+r]) must satisfy Obar-r >= 0.380 and Obar+r <= 0.437. If Obar-r < 0.380, rerun at the new O-. Items C2, C3 and |k|>=2 are unchanged. mid_k0F2's k-table inherits the same Theorem (P1/P2 hold for any k>=1, with t=kOmega/nu).

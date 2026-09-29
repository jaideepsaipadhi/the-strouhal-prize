# mid_lemA_int — rigorous rational upper bounds for the Lemma A0 constants (middle team; hand proof, no interval run)
Source formulas are FFA_LEMMA_A.md l.43-44 and l.93 (ACCEPTED). Parameters: k = 25/2, q = 2, R0 = 25, R = 100.
  N_k = 1 + sqrt(pi k/2)(4/3 + 1/k) = 1 + (53/15) sqrt(pi)    [sqrt(pi k/2) = (5/2)sqrt(pi)]
  P_2 = (1/2)B(1/2,1/2) = pi/2
  wake = (pi/4)(2 + 1/(2k))(1 + 6q/(q-1)) = (pi/4)(51/25)(13) = 6.63 pi
  K(2,25) = N_k/676 + (P_2 + wake)/25 = N_k/676 + 0.2852 pi
  K_G(R0) = (1/2)[3 sqrt(pi/2) + 4 + ln(25 R0) + 10 sqrt(pi) sqrt(2 R0)]/(1 + R0)
  (2 sqrt(pi/2) + sqrt(pi/2) = 3 sqrt(pi/2); 4 sqrt(pi k/2) = 10 sqrt(pi); 2kR0 = 25 R0.)

## Elementary rational majorants (each checkable by one squaring or a classical fact)
  pi <= 355/113 = 3.14159292... (classical; 355/113 - pi = 2.67e-7 > 0)
  sqrt(pi)   <= 1.77246   since 1.77246^2 = 3.14161... >= 355/113
  sqrt(pi/2) <= 1.25332   since 1.25332^2 = 1.570811 >= 355/226 = 1.5707965
  sqrt(50)   <= 7.07107   (square 50.00003);  sqrt(200) <= 14.14214 (square 200.0001)
  ln 2 <= 0.693148, ln 5 <= 1.60944: ln2 = 2 atanh(1/3), ln(5/4) = 2 atanh(1/9), with the series cut after 20 terms and the tail bounded by
  t^41/(41(1-t^2)). (True values 0.6931472, 1.6094379.)
Every product below is rounded UP at the last digit shown (directed rounding).

## Bounds
  N_k    <= 1 + 3.533334 * 1.77246 = 7.262692 -> N_k <= 7.2627          (true 7.262671; margin 2.9e-5)
  P_2    <= 355/226 <= 1.5707965                                       (margin 1.4e-7)
  wake   <= 6.63 * 355/113 = 20.828762                                 (true 20.828761; margin 1.8e-6)
  K(2,25) <= 7.2627/676 + 7.13*(355/113)/25 <= 0.010744 + 0.895983 = 0.906727 <= 0.9068   [TARGET MET, slack 7.3e-5]
  K_G(25):  3.75996 + 4 + 4 ln5 (<= 6.43776) + 10*1.77246*7.07107 (<= 125.33189) = 139.52961;  /52 -> K_G(25) <= 2.683262
  K_G(100): 3.75996 + 4 + (2 ln2 + 4 ln5 <= 7.824056) + 10*1.77246*14.14214 (<= 250.66378) = 266.24780; /202 -> K_G(100) <= 1.318059
  K_G(25) + K_G(100) <= 4.001321 <= 4.01                                                   [TARGET MET, slack 8.7e-3]
Caveat: the true sum is 4.0013, so the referee's rounded value "4.00" in MIDDLE_LOG is only 3-digit. Use 4.01 (or 4.0014), NOT 4.00.

## Cross-check (a few ms, exact Fractions; NOT needed for the proof)
mid_lemA_int_check.py uses exact rational arithmetic with the same upward majorants. It gives K(2,25) <= 0.9067259, K_G(25) <= 2.683253,
K_G(100) <= 1.318054, sum <= 4.001306, and it asserts both targets True.
Scope: these are bounds on the closed forms only. The validity of the formulas is inherited from FFA Lemma A0 (ACCEPTED_WITH_CAVEATS), including
its D-in restriction and the D-ext outer-layer caveat. No MORNING_RUNS entry.

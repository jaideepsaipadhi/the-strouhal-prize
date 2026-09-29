# mid-ext-debye-fix: Theorem D2, restated (supersedes MID_EXT_DEBYE.md §1 Theorem D2)

**Theorem D2 (corrected).** Let nu=0.04, R=25, Omega=0.3825, beta_j = sqrt(1/(4nu^2) + i j Omega/nu), zeta = beta_j R, j=0..5, and
mu_m = beta K_m'(zeta)/K_m(zeta) = beta (m/zeta - K_{m+1}/K_m). Let poly(m) = g0 + g1 m^2 + g2 m^4 (3 Debye terms, as in MID_EXT_DEBYE).
Use the Hankel expansion K_n(zeta) = sqrt(pi/(2zeta)) e^{-zeta} (S_n + R_n), where S_n = sum_{k<L} a_k(n) zeta^{-k} and **L = 26**.
Then for 0 <= m <= 24 and j = 0..5:
  |rho_3(m)|/|beta| <= |m/zeta - S_{m+1}/S_m - poly(m)| + (e_{m+1} + |S_{m+1}/S_m| e_m)/(|S_m| - e_m) <= **1.2759e-6**,
  |rho_3(m)| <= **1.5949e-5**,
with e_n = 2|a_L(n)| |zeta|^{-L} exp(|n^2-1/4|/|zeta|). The Hankel (ratio) part is <= 1.86e-34.

Proof. DLMF 10.40.10-11 (Olver Ch.7 §13) gives |R_n| <= e_n for |ph zeta| <= pi/2 (here Re zeta > 0, checked) and real n, **provided L >= n - 1/2**. The orders used are n = m, m+1 <= 25, so the condition needs L >= 24.5. L = 26 >= m_max + 3/2 satisfies it. (The old L = 12 was invalid for n >= 13.) The ratio bound is elementary: |(S1+R1)/(S0+R0) - S1/S0| <= (e1 + |q| e0)/(|S0| - e0), and |S0| > e0 is checked for every case. Everything is evaluated in Arb ball arithmetic (python-flint 0.9, 200 bits). The inputs 0.04 and 0.3825 are enclosed as balls, and the reported numbers are upper endpoints. QED

Evaluation: mid_extdebye2_arb.py, 0.15 s. Per-j |rho3| bounds are 1.5949, 1.5934, 1.5890, 1.5818, 1.5720 and 1.5598 (all e-5).
Status: VERIFIED (interval). This agrees with the referee's L=26 float re-run (1.595e-5). It closes caveat "not interval arithmetic" of the mid-ext-debye acceptance.
Unchanged scope: the bound holds for m <= 24 only (m > 24 goes to the exact tail), and for rows posed in v / a_m (F1) only. No MORNING_RUNS entry is needed or proposed.

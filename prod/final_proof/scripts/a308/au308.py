"""308 item 5: explicit inequality for T := a_U + sup_{x>=R0}|w_A| at R0 = 300, D = 1.47, target 0.0633 (cap 0.0911).
T <= kappa(rho) * c_N * A1^2 + 2E,  kappa = 3 C_U(rho) + s_R(rho),  C_U = 0.04429 + 0.03579 rho (277, IND),
s_R = nu^{-1/2} R0^{-1} rho + 1e-3 (similarity readout of the strip sup of w_R, u_y slack), E = w~ residual block (261 3.2).
arb for the arithmetic; C_U is IND (277), so the result is IND."""
from flint import arb, ctx
ctx.prec = 80
nu = arb(2)/65; R0 = 300
sR1 = 1/(nu.sqrt()*R0)
def kap(rho): return 3*(arb('0.04429') + arb('0.03579')*rho) + sR1*rho + arb('0.001')
print("s_R coefficient nu^-1/2/R0 =", sR1.str(6))
for rho in (0.5, 1, 1.5, 2):
    k = kap(arb(rho)); print(f"rho={rho}: kappa={k.str(5)}  c_N max at A1=0.50: 0.0633 -> {(arb('0.0633')/(k*arb('0.25'))).str(4)}, 0.0911 -> {(arb('0.0911')/(k*arb('0.25'))).str(4)}")
k1 = kap(arb(1))
print("rho=1 table: c_N, A1, T(E=0), room for 2E under 0.0633")
for cN in ('0.023', '0.15', '0.97', '7.47'):
    for A1 in ('0.45', '0.50', '0.55', '0.86'):
        T = k1*arb(cN)*arb(A1)**2
        print(f"  c_N={cN:5s} A1={A1}  T<={T.str(4):>12s}  room={(arb('0.0633')-T).str(3)}")
    print(f"  c_N={cN}: A1 max (E=0, 0.0633) = {((arb('0.0633')/(k1*arb(cN))).sqrt()).str(4)}")
# w~ block with Nt0 = Nt1 = 2e-5 (261 R7, IND), Sigma_U, e_in, a_in free
Nt = arb('2e-5'); Kq0 = 0.0285*Nt
E0 = 2*(arb('0.0490')*Nt + arb('0.0519')*Nt + 6.913*Kq0)
print("E with a_in=e_in=Sigma_U=0, Nt0=Nt1=2e-5:", E0.str(4))
print("E coefficients: E = a_in + 2[0.0490 Nt0 + 0.0519 sqrt(Nt0 Nt1)] + 13.83*max(0.0285 sqrt(Nt0Nt1), 3.471 e_in) + 445.3 Sigma_U")

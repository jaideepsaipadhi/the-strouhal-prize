# 254: IND model of the explicit Reynolds-response column w_R (float/numpy).
# Street model: k=+-1 only, omega_1 = A1(x) e^{i Im(lam) x} phihat(eta)/(x sqrt nu), phihat = c e^{-eta^2/4} (even OU flux mode),
# ||phihat||_{H_beta}=1 (beta=1/8), A1(x) = A1 e^{-gam1 (x-R)}; u_1 by frozen-x local-alpha Biot-Savart (242 Lemma S closure).
# k=0 response: phi_tau = phi_ee + (eta/2)phi_e + phi + S,  S = nu^{1/2} x^2 q,  q = sum_{k=+-1} u_k.grad omega_{-k}
# (pure OU = BL exact-Oseen far operator; the eps-deficit coupling of the group-A operator is measured separately, not solved).
# Output per A1 = 1 (everything scales exactly as A1^2).
import numpy as np, sys
nu = 2/65; R = 200.0; Om = float(sys.argv[1]) if len(sys.argv)>1 else 0.45660
D = float(sys.argv[2]) if len(sys.argv)>2 else 1.4557
gam1 = float(sys.argv[3]) if len(sys.argv)>3 else 4.75e-3
beta = 0.125
import os
TW = float(os.environ.get('TWIST','0')); MODE = os.environ.get('MODE','exact')
lam = (1 - np.sqrt(1 + 4j*nu*Om))/(2*nu)
lamx = -gam1 + 1j*lam.imag            # x-derivative symbol used for the street (envelope rate gam1)
alpha = np.sqrt(-lam**2);  alpha = alpha if alpha.real > 0 else -alpha
n = 561; E = 14.0; eta = np.linspace(-E, E, n); de = eta[1]-eta[0]
c = 1/np.sqrt(np.sum(np.exp(-eta**2/2 + beta*eta**2))*de)
ph = c*np.exp(-eta**2/4)*np.exp(1j*TW*eta**2); php = (-eta/2 + 2j*TW*eta)*ph
wgt = np.where(np.abs(eta) <= 6, np.exp(eta**2/4), np.exp(9.0)*(np.abs(eta)/6)**6.92)   # group-A weight w
dt = 0.008; T = 3.2; nt = int(T/dt)
# CN for phi_tau = L phi + S  (L = d2 + (eta/2) d1 + 1), Dirichlet at +-E
main = -2/de**2 + 1.0; up_ = 1/de**2 + eta/(4*de); lo_ = 1/de**2 - eta/(4*de)
Lm = np.diag(np.full(n, main)) + np.diag(up_[:-1], 1) + np.diag(lo_[1:], -1)
Lm[0, :] = 0; Lm[-1, :] = 0
I = np.eye(n); Ainv = np.linalg.inv(I - dt/2*Lm); B = I + dt/2*Lm
def street(x):
    s = np.sqrt(nu*x); y = s*eta; A = np.exp(-gam1*(x-R))
    om = A*ph/(x*np.sqrt(nu))                           # complex phase dropped: q is phase-free
    omy = A*php/(x*np.sqrt(nu))/s
    K = np.exp(-alpha*np.abs(y[:, None]-y[None, :]))/(2*alpha)
    psi = K @ om * (s*de)
    Ky = -np.sign(y[:, None]-y[None, :])*alpha*K
    psiy = Ky @ om * (s*de)
    u1 = psiy; v1 = -lamx*psi
    # q = 2 Re( u_1 d_x conj(om) + v_1 d_y conj(om) ), d_x conj(om) = conj(lamx) conj(om)
    q = 2*np.real(u1*np.conj(lamx)*np.conj(om) + v1*np.conj(omy))
    if MODE == 'mod': q = np.sign(eta)*2*(np.abs(u1)*np.abs(lamx)*np.abs(om) + np.abs(v1)*np.abs(omy))
    return q, np.max(np.hypot(np.abs(u1), np.abs(v1))), np.max(np.abs(om)), np.max(np.abs(lamx*om)+np.abs(omy))
phi = np.zeros(n); taus = []; out = []; SNL = []; SC = []; phiold = np.zeros(n)
epsc = D/(2*np.sqrt(np.pi*nu)); Gs = np.exp(-eta**2/4); phD = D*eta*Gs/(4*np.sqrt(np.pi*nu))
phDe = np.gradient(phD, de)
Sprev = None; Dw_win = []; Sw = []
supU = supW = supOm = supG = supWU = 0; Nw = 0; mom = 0.0; supS = 0
for it in range(nt+1):
    tau = it*dt; x = R*np.exp(tau)
    q, U1, O1, G1 = street(x)
    S = np.sqrt(nu)*x**2*q
    Sw.append(np.sqrt(np.sum(S**2*wgt)*de))
    if it > 0:
        phi = Ainv @ (B @ phi + dt/2*(S + Sprev))
    Sprev = S
    # diagnostics of w_R at this x (BL velocity, exact in OU form; 243 sec 1.1)
    f = np.cumsum(phi[::-1])[::-1]*de                  # f = int_eta^inf phi
    u = f/np.sqrt(x); om_R = phi/(np.sqrt(nu)*x)
    Iq = np.cumsum(S)*de; Iq -= np.interp(0, eta, Iq)
    v = -np.sqrt(nu)*(phi + Iq)/x
    Wt = np.sqrt((1 + x + nu*eta**2/2)*(1 + nu*eta**2/2))
    phe = np.gradient(phi, de); pht = (phi - phiold)/dt if it > 0 else 0*phi; phiold = phi.copy()
    om_x = (-phi + pht - eta/2*phe)/(np.sqrt(nu)*x**2); om_y = phe/(np.sqrt(nu)*x*np.sqrt(nu*x))
    SNL.append(np.sqrt(np.sum((np.sqrt(nu)*x**2*(u*om_x + v*om_y))**2*wgt)*de))
    uD = epsc/np.sqrt(x)*Gs; vD = 0.5*epsc/np.sqrt(x)*np.sqrt(nu/x)*eta*Gs
    oD_x = (-phD - eta/2*phDe)/(np.sqrt(nu)*x**2); oD_y = phDe/(np.sqrt(nu)*x*np.sqrt(nu*x))
    SC.append(np.sqrt(np.sum((np.sqrt(nu)*x**2*(uD*om_x + vD*om_y + u*oD_x + v*oD_y))**2*wgt)*de))
    supU = max(supU, np.max(np.hypot(u, v))); supWU = max(supWU, np.max(Wt*np.abs(u)))
    supOm = max(supOm, np.max(np.abs(om_R))); Nw = max(Nw, np.sqrt(np.sum(phi**2*wgt)*de))
    supW = max(supW, np.max(Wt*np.abs(om_R)))
    mom = np.sum(eta*phi)*de
    if it % 100 == 0:
        out.append((x, np.max(np.abs(u)), np.max(np.abs(om_R)), np.sqrt(np.sum(phi**2*wgt)*de), np.sqrt(nu)*mom))
    supS = max(supS, U1)
# data norm: window-L2 in tau of ||S||_w, unit windows
Sw = np.array(Sw); win = int(1/dt)
Dw = max(np.sqrt(np.sum(Sw[i:i+win]**2)*dt) for i in range(0, len(Sw)-win))
win2=int(1/dt); f2=lambda a: max(np.sqrt(np.sum(np.array(a)[i:i+win2]**2)*dt) for i in range(0,len(a)-win2))
print('D_w(S_NL) per A1^4 = %.4g ; D_w(S_cross, D=%.4g) per A1^2 = %.4g' % (f2(SNL), D, f2(SC)))
print('lambda_1 = %.6g%+.6gi, alpha = %.5g%+.5gi' % (lam.real, lam.imag, alpha.real, alpha.imag))
print('street model at R (A1=1): sup|U1| %.4g  sup|om1| %.4g  sup|grad om1| %.4g' % street(R)[1:])
print('per A1^2:  D_w(S) = %.4g   sup_tau||phi_R||_w = %.4g' % (Dw, Nw))
print('per A1^2:  sup|w_R| = %.4g   sup W|u_R| = %.4g   sup|om_R| = %.4g (= BL |d_y u_R|)   sup W|om_R| = %.4g' % (supU, supWU, supOm, supW))
print('momentum transfer Delta D_R(x) = sqrt(nu) int eta phi_R:')
for r in out: print('  x %8.1f  sup|u_R| %.4g  sup|om_R| %.4g  ||phi||_w %.4g  dD %.4g' % r)

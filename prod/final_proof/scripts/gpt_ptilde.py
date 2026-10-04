#!/usr/bin/env python3
"""98_G_PTILDE: rigorous constant for the g<-Ptilde column (item A5, fix (b)).

C_tr^2 := int_A W(x)^-2 dx,  A = {98 < r < 99},  W^2 = (1+r)(1+r-x1).
Angular integral exact: int_0^{2pi} dth/(1+r-r cos th) = 2pi/sqrt(1+2r).
So C_tr^2 = 2pi int_98^99 r/((1+r) sqrt(1+2r)) dr   (arb, rigorous).
G_P := C_tr * sup_{k>=K_E} w_k/omega_k = C_tr*sqrt(K_E)/(1+K_E)   (w_k=|k|^1/2, omega_k=(1+|k|)^s(1+K_E)^(1-s), s>=1/2).
Entries (78 sec 5.2 pattern, 78 plug-ins, IND): g<-P = Gh*d*G_P, t<-P = gT*lY*d*G_P, c<-P = d(kct gT lY + kcg Gh) G_P.
"""
import sys
from flint import arb, acb, ctx
ctx.prec = 128
KE = int(sys.argv[1]) if len(sys.argv) > 1 else 290

f = lambda r, _: r / ((1 + r) * (1 + 2 * r).sqrt())
I = acb.integral(f, 98, 99).real * 2 * arb.pi()
Icf = 2 * arb.pi() * 98 / (99 * arb(197).sqrt())        # monotone closed-form upper bound
Ctr = I.sqrt()
print("C_tr^2 (arb)          =", I.str(12, radius=True))
print("C_tr^2 closed-form UB =", Icf.str(12, radius=True), " ok:", bool(I < Icf))
print("C_tr                  =", Ctr.str(12, radius=True))
print("trivial sqrt|A|/sqrt99=", ((arb.pi() * 197).sqrt() / arb(99).sqrt()).str(8))
ratio = arb(KE).sqrt() / (1 + KE)
# check sup over k>=K_E is at k=K_E: d/dk [k^.5/(1+k)^s] <0 for k>1 when s>=1/2 (s=1/2 limit -> monotone increasing to 1? check)
for s in (0.75, 1.0):
    vals = [(arb(k).sqrt() / ((1 + arb(KE)) ** (1 - s) * (1 + arb(k)) ** s)) for k in (KE, KE + 1, 2 * KE, 100 * KE)]
    print(f"s={s}: weight ratios at K,K+1,2K,100K:", [v.str(6) for v in vals])
GP = Ctr * ratio
print("G_P = C_tr*sqrt(K_E)/(1+K_E) =", GP.str(10, radius=True))

# 78 plug-ins (IND, 78 sec 4.2/5.2): Gamma_hat_E, d, g_T*l^Y*d (=t<-l/G_l), c<-l/G_l
Gh, d = arb("0.588"), arb("2.08")
tl, cl, Gl = arb("1.56"), arb("31.3"), arb("0.844")
g = Gh * d * GP; t = tl / Gl * GP; c = cl / Gl * GP
print("g<-P =", g.str(5), "* th_g/th_P")
print("t<-P =", t.str(5), "* th_T/th_P")
print("c<-P =", c.str(5), "/ th_P")
print("compare lift g<-l = 1.03 th_g/th_l ; ratio g<-P / g<-l =", (g / arb("1.03")).str(4))
# per-mode sharper (not used): P(1_A grad q) = dist to gradients; m=0 trace part is an exact gradient.

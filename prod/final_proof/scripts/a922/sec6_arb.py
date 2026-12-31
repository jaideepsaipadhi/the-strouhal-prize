"""922: all numbers in the proofs of section 6 of the paper (and the two small terms of Lemma 7.2 that use the same arguments), computed again in ball arithmetic from the constants AS PRINTED there.
   Each line: name, computed upper bound, number in the text.  Nothing is imported from the other programs.     usage: sec6_arb.py"""
from flint import arb, ctx
ctx.prec = 100
A = lambda s: arb(s)
bad = []
def le(name, value, text):
    ok = bool(value <= A(text)); print('%-74s %-12s <= %s%s' % (name, value.str(5, radius=False), text, '' if ok else '      FALSE')); ok or bad.append(name)
def ge(name, value, text):
    ok = bool(value >= A(text)); print('%-74s %-12s >= %s%s' % (name, value.str(5, radius=False), text, '' if ok else '      FALSE')); ok or bad.append(name)
nu, eta, d0 = A('.04'), A('.3'), A('.2'); R = A(209999)
eps0 = lambda r: 20 * ((r / 400) ** A('.8') - 1 - A('.8') * (r / 400).log())
E = lambda r: A('4.25') + eps0(r); w0 = lambda r: d0 * (A('.676') * A('4.25') + (eps0(r) if r > 400 else 0))
rEp = lambda r: 16 * ((r / 400) ** A('.8') - 1)                                                   # r E0'(r)
half = A(1) / 2; s2 = A(2).sqrt()
# constants of the wake, as printed
u1, u1L2, d1u1L2, d2u1, d2u1L2, u2, u2L2, yu1, g0, g1, g2 = [A(v) for v in '1.99 1.41 .611 4.26 3.52 .171 .141 .342 1.41 .684 17.1'.split()]
d1u1, yS, ySL2, y1SL2, P1, P2, P3 = [A(v) for v in '1.00 .731 .61 .506 .225 .226 .452'.split()]
K1 = A('1.71'); Th = A('1.875') / A(100).log()                                                     # |K'| r , |theta'| r
print('--- the known norms')
ge("|K'| r: 1.71 >= 1.875/ln 3", K1, str(1.7068)); le('1.875/ln 3', A('1.875') / A(3).log(), '1.71')
le('E0 d0/w0', E(R) * d0 / w0(R), '1.001'); le('(eta nu)^(-1/2)', (eta * nu) ** (-half), '9.13'); gg = A('9.13')
le('int w0 psi_xy^2', A('1.6'), '2')
le('E0^(1/2) phi/y', 2 * (A('1.001') / d0).sqrt(), '4.48'); ge('E0(R2)^(1/2)', E(R).sqrt(), '53.7'); ER = A('53.71'); le('E0(R2)^(1/2) from above', E(R).sqrt(), '53.71')
le('r^0.8/w0 at R2', R ** A('.8') / w0(R), '31.6'); ge('w0(R2)', w0(R), '576')
le("r E0'/E0 at R2", rEp(R) / E(R), '.83')
le('weighted norm of psi_y', 5 * (A('31.6') * 2).sqrt() + 3 * gg, '67.2'); G = A('67.2')
print('--- Lemma 6.1')
le('first part of m(R2)', (R.sqrt() / (A('.3') * 576)).sqrt(), '1.63'); le('second part of m(R2)', (1 / (4 * R.sqrt())).sqrt() * gg, '.22')
m = A('1.85')
le("|m'|_2", (1 / (R.sqrt() * 576)).sqrt() + gg / (2 * s2 * R ** A('.75')), '2.3e-3'); mp = A('2.3e-3')
n = 4000; a, b = A(250), R; I = A(0); x0 = a
for i in range(n):                                                                                 # w0 increases: upper sum
    x1 = a * (b / a) ** (A(i + 1) / n); I += (x1 - x0) / w0(x0); x0 = x1
le('|m| for 250 < |x| < R2', m + (I / R.sqrt()).sqrt(), '4.2')
le('|m| for |x| < 250', A('4.2') + (A(250) / (2 * R.sqrt())).sqrt() * gg / s2, '9')
print('--- Lemma 6.2')
le('first part', 2 * (yS / R.sqrt() + P2 / R) * A('4.48') * A('1.001') * (2 / d0).sqrt(), '.05')
c = (y1SL2 + Th * ySL2) * A('1.001')                                                               # 1.001: r instead of x in E0
k1 = (E(R) * c ** 2 * m ** 2 / (A('.97') * R ** A('1.5'))).sqrt(); k2 = gg / s2 * ER * c / R; k3 = (P3 + Th * P2) * ER / R * G      # wake part with m , with N ; potential part
print('   parts: %s %s %s' % tuple(v.str(4, radius=False) for v in (k1, k2, k3)))
le('wake part', k1 + k2, '.0091'); le('   times 2 E0^(1/2) phi/y', 2 * A('4.48') * A('.0091'), '.082'); le('potential part', 2 * (A('1.001') / d0).sqrt() * k3, '.043'); le('together', A('.05') + A('.082') + A('.043'), '.2')
print('--- Lemma 6.3 (i)')
le('E^(-1/2) grad(E phi)', A('1.83') * (A('1.001') / d0).sqrt(), '4.1'); Ep = A('4.1')
le('|u1| E0^(1/2)', (u1 / R.sqrt() + P1 / R) * ER, '.234'); U = A('.234')
le('sup |u1|', u1 / R.sqrt() + P1 / R, '.0044'); us = A('.0044'); le('r |u2|', u2 * A('1.001') + P1, '.4'); v2 = A('.4'); le('|y u1|', yu1 + P1, '.57')
le("T'11, main part", 2 * U * Ep, '1.92')
f = 1 / (1 - us); phr = (A('1.001') / d0).sqrt() / A('53.7'); phy = A('4.48') / A('53.7')
le("T'11, rest", 2 * v2 / R * ER * Ep + 2 * f * (v2 * phr + v2 ** 2 / R * G), '.05')
u2m = u2L2 * m * (1 / (A('.8') * R.sqrt())).sqrt() + gg / s2 * u2L2 / R.sqrt()                     # u2w psi_y: with m and with N
le("T'12 with the factor 2^(1/2)", s2 * (U * Ep + f * (A('.57') * phy + us * v2 * G) + u2m + v2 / R * ER * Ep), '1.65')
psx = f * (phr + v2 / R * G)                                                                       # |psi_x/r|_2
rest = 2 * (d2u1 / R + P2 / R ** 2) * ER * Ep + 2 * K1 / R * U * Ep + 2 * (d1u1 * R ** (-half) + P2 / R) * (psx + ER / R * Ep) + 2 * K1 * v2 / R * (psx + ER / R * Ep)
le("d_y T'11: terms with derivatives of u or K", rest, '.01'); le("d_y T'11: factor of |grad v_s|", 2 * us + 2 * v2 / R, '.01'); le("d_y T'11: factor of y", (2 * us * gg + A('.01')) / 10, '.01')
print('--- Lemma 6.3 (ii)')
le('u1 psi_xy', (4 * (u1 ** 2 * A('1.0005') / (A('.8') * 576))).sqrt() * s2, '.27')
i1 = R ** (-half / 2) * (1 - A(3) ** (-A('.4'))) / A('.4'); i2 = R ** (-half / 2) * A(3) ** (-A('.4')) / A('.4')      # int x^(-5/4) (R/x)^.15 over (R, 3R) and (3R, oo)
c1, c2 = 2 * (d1u1L2 + K1 * u1L2), 2 * d1u1L2
le('wake part of h, with m', m * (c1 * i1 + c2 * i2), '.65'); le('wake part of h, with N', gg / s2 * (c1 ** 2 * (1 / R - 1 / (3 * R)) + c2 ** 2 / (3 * R)).sqrt(), '.08')
ho = P2 + K1 * P1; pi = arb.pi()
pot = ho * (2 * m * (pi / 2).sqrt() / (A('.65') * R.sqrt()) + (2 * pi / R).sqrt() * A('4.2') + 500 * (A(2) / (3 * (R - 1) ** 3)).sqrt() * 9 + gg / s2 * (4 / R + 2 * pi / (A('1.5') * R ** A('1.5'))).sqrt())     # half of the potential part of h
le('potential part of h', 2 * pot, '.12')
le("d_y T''12", pot + P1 * (4 / R).sqrt() * gg, '.06'); le("d_x T''12", pot + P1 * (4 / R).sqrt() * gg / s2, '.06')
le('f1 together', A('.27') + A('.65') + A('.08') + A('.12') + A('.06'), '1.26')
print('--- Lemma 6.3 (iii)')
le('2 u1p psi_y', 2 * P1 * G, '30.3'); le('u2p psi_y', P1 * G, '15.2'); le('its derivative', 2 * (P1 * gg + ho * G) / R, '4.2e-4'); le('half of it', (P1 * gg + ho * G) / R, '2.1e-4')
le('potential part', half * (A('30.3') * A('4.2e-4')).sqrt() + (A('15.2') * A('2.1e-4')).sqrt(), '.12')
le('wake without the mean', s2 * u1L2 * gg, '18.3'); le('its derivative', 2 * (us * gg + (d2u1L2 / R.sqrt() + K1 / R * u1L2) * gg / s2), '.18'); le('together', half * (A('18.3') * A('.18')).sqrt(), '.91')
N1 = 2 * g0 * mp + 2 * (g1 + K1 * g0) * m * (1 / (A('1.3') * R)).sqrt(); le('|d_x H^|', N1, '.032'); N1 = A('.032')
le('coefficient of h^(-0.7)', m * R ** A('.15') * g0 * ((g2 / g0) ** A('.7') * (1 / A('.7') + 1 / A('1.3'))).sqrt(), '59'); le('coefficient of h^(-2)', m * g2 / R.sqrt(), '.07')
lo, hi = A('1e-11'), A('2.2'); le('low part', 59 * lo ** A('.3') / A('.3'), '.10'); le('high part', A('.07') / hi, '.04')
le('mean part', (A('.10') + N1 * (hi / lo).log() + A('.04')) / pi, '.32'); le('(iii) together', A('.12') + A('.91') + A('.32'), '1.4')
print('--- two terms in the proof of Lemma 7.2')
R1 = A(1400); f1 = 1 / (1 - A('.135')); kap = rEp(R1) / E(R1); G1 = 5 * (2 * R1 ** A('.8') / w0(R1)).sqrt() + 3 * gg
e1 = E(R1) * d0 / w0(R1)                                                                           # E0 <= e1 w0/d0 for r > R1
b = f1 * ((e1 / d0).sqrt() / E(R1).sqrt() + A('.0027') * G1) / R1.sqrt() + (1 + kap) * (e1 / d0).sqrt() * E(R1).sqrt() / R1 ** A('1.5')
le('r^(-3/2) b for r > R1', b, '.026'); le('2 zeta |d_y u2| |b|', 2 * A('3.5e-4') * A('5.17e5').sqrt() + 2 * A('1.7') * A('.026'), '.6')
le('the term with d_y K', 2 * K1 * A('.57') / R * G + 2 * K1 / R * (U * Ep + v2 * psx + v2 / R * ER * Ep), '.1'); le('last terms of T_1prime', A('.6') + A('.1') + A('.1'), '1')
print('ALL TRUE' if not bad else 'NOT TRUE: ' + ' ; '.join(bad))

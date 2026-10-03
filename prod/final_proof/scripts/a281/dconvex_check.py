# Sanity check (NOT part of the proof; 281 is analytic): for d(z)=|z|-x,
# verify d(p)-d(q) <= grad d(p).(p-q) <= psi(p-q) with tau=1-x_p/r_p, a_y=|y_p|/r_p,
# and <= psi with the fixed cell row (a_y=1, tau=1) when x_p>=0. mpmath 50 digits.
import random, mpmath as mp
mp.mp.dps = 50
random.seed(281); worst = mp.mpf(-1e9); n = 0
for _ in range(200000):
    r = mp.mpf(random.uniform(199, 2000)); th = mp.mpf(random.uniform(-mp.pi, mp.pi))
    px, py = r*mp.cos(th), r*mp.sin(th)
    zx, zy = mp.mpf(random.uniform(-0.3, 0.3)), mp.mpf(random.uniform(-0.2, 0.2))
    qx, qy = px-zx, py-zy
    d = lambda x, y: mp.hypot(x, y) - x
    tau, ay = 1 - px/r, abs(py)/r
    lhs = d(px, py) - d(qx, qy)
    lin = (px/r - 1)*zx + (py/r)*zy
    psi = ay*abs(zy) + tau*max(0, -zx)
    assert lhs <= lin + mp.mpf(10)**-40 and lin <= psi + mp.mpf(10)**-40 and psi >= 0
    if px >= 0: assert psi <= abs(zy) + max(0, -zx) + mp.mpf(10)**-40
    worst = max(worst, lhs - lin); n += 1
print('checked', n, 'max(d(p)-d(q)-grad.z) =', mp.nstr(worst, 5), '(must be <= 0)')

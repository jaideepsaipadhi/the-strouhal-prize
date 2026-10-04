"""kappa.py -- choose kappa_k for GAL_ENRICH on the production orbit (ENRICH_SPEC §1, P10).

Sign convention.  gal_core: psi = sum c[k] e^{ik tau}; a street wave e^{ik(Omega t - kx x)} has radial factor e^{-i kx r}
(x ~ r on the wake), so in the spec's W = exp(i kappa (r - a)) the harmonic k >= 1 needs kappa_k = -kx_k (NEGATIVE real
part).  phase358's theta_k = d arg c_k / dr is exactly this kappa_k (gamma_k = -d ln A/dr gives Im kappa_k = -gamma_k... with
W ~ e^{-Im(kappa) r}: Im kappa_k = gamma_k).

Oseen reference: d_t w + d_x w = nu Lap w, mode e^{i(k Omega t - kx x)}:  nu kx^2 - i kx + i k Omega = 0, downstream root
kx = (i - sqrt(-1 - 4 i nu k Omega)) / (2 nu) ~ k Omega - i nu (k Omega)^2  =>  linear Oseen gives kappa_k ~ k kappa_1.

usage: python3 kappa.py [phase358_json ...] [--re R_E] [--h H]
"""
import sys, json, math, cmath

OMEGA = 0.4392314457

# v91 (ENRICH_SPEC 'v91 changes' (d)): real R300 orbit, phase358 downstream phase rate theta_k (per unit length) --
# the street moves RIGIDLY, so kappa_k ~ theta_1 for all k (NOT k*kappa_1).  Production string below.
MEASURED_R300 = {1: -0.396, 2: -0.446, 3: -0.441, 4: -0.435, 5: -0.441, 6: -0.465, 7: -0.442, 8: -0.445}
PROD_GAL_ENRICH = "40," + ",".join(["%g" % MEASURED_R300[1]] + ["%d:%g" % (k, v) for k, v in sorted(MEASURED_R300.items()) if k >= 2])
PROD_GAL_GRADE = "40,30"
NU = 2.0 / 65


def oseen_kx(k, Om=OMEGA, nu=NU):
    s = cmath.sqrt(-1 - 4j * nu * k * Om)
    roots = [(1j + s) / (2 * nu), (1j - s) / (2 * nu)]
    return min(roots, key=lambda z: abs(z - k * Om))          # the convected (downstream) branch


def oseen_kappa(k, Om=OMEGA, nu=NU):
    """spec-convention kappa_k = -kx_k."""
    return -oseen_kx(k, Om, nu)


def measured(path):
    d = json.load(open(path))
    return d["Omega"], {p["k"]: complex(p["theta"], p["gamma"]) for p in d["per_k"]}


def recommend(meas=None, r_e=40.0, h=11.0, rigid=True):
    """kappa_k: measured theta_k if given (street moves rigidly in the measurement -> theta_k ~ theta_1),
    else Oseen.  Imag part dropped by default (decay is carried by the polynomial envelope)."""
    if meas:
        kap = {k: complex(round(v.real, 3), 0.0) for k, v in meas.items()}
    else:
        kap = {1: complex(round(oseen_kappa(1).real, 4), 0.0)}
    k1 = kap[1].real
    w = math.floor(100 * h * abs(k1) / (2 * math.pi)) / 100           # element must be >= w wavelengths
    parts = ["%g" % r_e, "%g" % k1] + ["%d:%g" % (k, v.real) for k, v in sorted(kap.items()) if k >= 2]
    parts.append("w=%g" % w)
    return kap, ",".join(parts)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    print("Oseen (Omega=%.10f, nu=2/65): spec kappa_k = -kx_k" % OMEGA)
    for k in range(1, 5):
        z = oseen_kappa(k); print("  k=%d  kappa=%+.5f%+.5fj   k*kappa_1=%+.5f" % (k, z.real, z.imag, k * oseen_kappa(1).real))
    meas = {}
    for p in args:
        Om, m = measured(p); print("%s (Omega=%.4f):" % (p, Om))
        for k, v in m.items():
            print("  k=%d theta=%+.4f gamma=%+.4f  k*theta1=%+.4f  Oseen(k, this Omega)=%+.4f"
                  % (k, v.real, v.imag, k * m[1].real, oseen_kappa(k, Om).real))
        meas = m
    kap, s = recommend(meas or {1: -0.42 + 0j, 2: -0.42 + 0j, 3: -0.42 + 0j, 4: -0.42 + 0j})
    print('GAL_ENRICH="%s"' % s)

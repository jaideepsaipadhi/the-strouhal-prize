"""rs_spectrum.py (157) -- angular spectrum of the PHYSICAL vorticity zeta(r, theta, tau) of pol_k16 at fixed r
(referee "130-133/134-137": is 136's m-flatness a coefficient-norm artifact?).

zeta_{k,m}(r) = total vorticity (perturbation + gal_core base field) evaluated pointwise at r, per time harmonic k.
Reports, per r:  |zeta_k|_m profile for k = 0, 1, 2 and the k-summed (Parseval over tau) profile, the fitted
e-fold rate per m on |m| in [4, 40], the relative tail T(m) = (sum_{|m'|>m} / sum_all)^{1/2}, the pile-up ratio
|zeta_48| / |zeta_40|, and m_eps(r) (first m with T < eps; extrapolated by the fitted exponential/Gaussian law
when not reached inside M = 48, flagged 'X').  Wake model: T_G(m) ~ exp(-(m sigma)^2/2), sigma = f sqrt(2 nu r)/r.
Usage: OMP_NUM_THREADS=2 python3 rs_spectrum.py            (~20 s)   -> rs_spectrum.log / rs_spectrum.json
"""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "2")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "gal"))
import numpy as np
import gal_core as gc

ORB = "/root/cyl/dnsval/pol_k16.npz"
RADII = [1.0, 1.1, 1.3, 1.6, 2.0, 2.5, 3.2, 4.0, 5.0, 6.0, 7.5, 10.0, 13.0, 17.8, 24.0, 31.6, 42.0, 56.0, 75.0, 90.0, 99.0]
EPS = [1e-3, 1e-6, 1e-10, 1e-13]


def load():
    d = np.load(ORB, allow_pickle=True)
    size = "16,10,48,16"
    core = gc._core_for(size)
    c, Om = gc.unpack_x(d["x"], size)
    return core, c, Om


def zeta_at(core, c, r):
    """(2K+1, 2M+1) complex zeta_{k,m}(r), total vorticity (base added at k = 0)."""
    b = core.basis
    rr = np.array([r])
    P0, P1, P2 = (b.eval(rr, dd)[0] for dd in range(3))
    M, K = core.M, core.K
    mv = np.arange(-M, M + 1)
    ops = P2[None, :] + P1[None, :] / r - (mv ** 2)[:, None] * P0[None, :] / r ** 2   # (nm, n)
    z = -np.einsum("kmj,mj->km", c, ops)
    _, _, bz, _ = core.base_fields(rr)
    bz = np.asarray(bz)
    if bz.ndim == 2 and bz.shape[0] == 2 * M + 1:            # (nm, nr) layout
        z[K] += bz[:, 0]
    elif bz.ndim == 3:                                         # (nk, nm, nr) layout
        z += bz[..., 0]
    return z


def tail(prof):
    """prof[m] = |zeta|_m^2 summed over +-m, m = 0..M;  T(m) = sqrt(sum_{m'>m} / total)."""
    tot = prof.sum()
    cs = np.cumsum(prof[::-1])[::-1]
    return np.sqrt(np.append(cs[1:], 0.0) / max(tot, 1e-300))


def analyse(prof, M, r, nu):
    a = np.sqrt(prof)
    ms = np.arange(4, 41)
    good = a[ms] > 0
    slope, icpt = np.polyfit(ms[good], np.log(a[ms[good]] + 1e-300), 1)
    T = tail(prof)
    pile = a[M] / max(a[40], 1e-300)
    meps = {}
    for e in EPS:
        hit = np.nonzero(T < e)[0]
        if len(hit) and hit[0] < 40:
            meps[e] = (int(hit[0]), "")
        elif slope < -1e-3:
            # geometric extrapolation from m = 40: T(m) ~ T(40) * exp(slope (m - 40))
            meps[e] = (int(np.ceil(40 + np.log(e / max(T[40], 1e-300)) / slope)), "X")
        else:
            meps[e] = (None, "X")
    sig = np.sqrt(2 * nu * r) / r
    return dict(rate=float(slope), T=T, pile=float(pile), meps=meps, sigma1=float(sig), a=a)


def main():
    core, c, Om = load()
    M, K, nu = core.M, core.K, core.nu
    out = []
    print(f"pol_k16 16,10,48,16  Om={Om:.10f}  nu={nu:.6f}")
    print("per r: e-fold rate per m (fit |m| 4..40), tail T(m) at m=8/16/24/32/40, pile |z48|/|z40|, m_eps (X = extrapolated)")
    for r in RADII:
        z = zeta_at(core, c, min(r, 99.999))
        rec = dict(r=r)
        for lab, rows in (("k0", [K]), ("k1", [K - 1, K + 1]), ("k2", [K - 2, K + 2]), ("all", list(range(2 * K + 1)))):
            p2 = (np.abs(z[rows]) ** 2).sum(0)              # (nm,)
            prof = np.array([p2[M]] + [p2[M + m] + p2[M - m] for m in range(1, M + 1)])
            A = analyse(prof, M, r, nu)
            rec[lab] = dict(norm=float(np.sqrt(prof.sum())), rate=A["rate"], pile=A["pile"],
                            T={m: float(A["T"][m]) for m in (8, 16, 24, 32, 40)},
                            meps={f"{e:g}": A["meps"][e] for e in EPS},
                            prof=[float(A["a"][m]) for m in (0, 1, 2, 4, 8, 16, 24, 32, 40, 44, 48)])
            if lab == "all":
                rec["sigma1"] = A["sigma1"]
                # f fitted: Gaussian through T(16), T(32): -ln T = (m sigma)^2 / 2 + c  => sigma^2 = 2 (lnT16 - lnT32) / (32^2 - 16^2)
                t16, t32 = A["T"][16], A["T"][32]
                rec["f_fit"] = float(np.sqrt(max(2 * np.log(t16 / t32) / (32 ** 2 - 16 ** 2), 0)) / A["sigma1"]) if t32 > 0 else None
        out.append(rec)
        a = rec["all"]
        print(f"r={r:6.2f} |z|={a['norm']:.2e} rate={a['rate']:+.3f} T8..40=" +
              " ".join(f"{a['T'][m]:.1e}" for m in (8, 16, 24, 32, 40)) +
              f" pile={a['pile']:.2f} f_fit={rec['f_fit'] if rec['f_fit'] is None else round(rec['f_fit'], 2)} m_eps=" +
              " ".join(f"{v[0]}{v[1]}" for v in a["meps"].values()) +
              "  | k0/k1/k2 rate " + "/".join(f"{rec[l]['rate']:+.3f}" for l in ("k0", "k1", "k2")))
    json.dump(out, open(os.path.join(HERE, "rs_spectrum.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()

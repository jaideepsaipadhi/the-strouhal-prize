"""141: truncation defect of the Re=65 Galerkin root, measured by embedding into larger sizes.
res_embed.py spectra|embed  (reads /root/cyl/dnsval/pol_k{8,16}.npz)."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "gal"))
import gal_core as gc, gal_fourier as gf

def load(name):
    d = np.load("/root/cyl/dnsval/%s.npz" % name, allow_pickle=True)
    meta = json.loads(str(d["meta"])); s = meta["size"]
    size = "%d,%d,%d,%d" % (s["elems"], s["p"], s["M"], s["K"])
    c, Om = gc.unpack_x(d["x"], size)
    return size, c, Om

def radial_map(size_c, size_f):
    bc, bf = gc._core_for(size_c).basis, gc._core_for(size_f).basis
    r = np.concatenate([np.linspace(a, b, 60) for a, b in zip(bf.nodes[:-1], bf.nodes[1:])])
    T, *_ = np.linalg.lstsq(bf.eval(r, 0), bc.eval(r, 0), rcond=None)
    err = np.abs(bf.eval(r, 0) @ T - bc.eval(r, 0)).max()
    return T, err            # c_f = c_c @ T.T

def embed(c, Kc, Mc, Kf, Mf, T=None):
    if T is not None: c = c @ T.T
    out = np.zeros((2*Kf+1, 2*Mf+1, c.shape[2]), complex)
    out[Kf-Kc:Kf+Kc+1, Mf-Mc:Mf+Mc+1] = c
    return out

def split(R, Kc, Mc, jin=None):
    """residual norm on the old index set (k,m,j) vs outside it"""
    Kf, Mf = (R.shape[0]-1)//2, (R.shape[1]-1)//2
    mask = np.zeros(R.shape, bool)
    mask[Kf-Kc:Kf+Kc+1, Mf-Mc:Mf+Mc+1] = True
    return mask

def res_c(c, Om, size):
    x = gc.pack_x(c, Om); r = gc.residual(x, size)
    C = gc._core_for(size)
    return gf.unpack(r[:-1].reshape(-1, C.n), C.K, C.M, -1)

def per_k(A):
    K = (A.shape[0]-1)//2
    return [float(np.sqrt(np.sum(abs(A[K+k])**2) + (k > 0)*np.sum(abs(A[K-k])**2))) for k in range(K+1)]

def per_m(A):
    M = (A.shape[1]-1)//2
    return [float(np.sqrt(np.sum(abs(A[:, M+m])**2) + (m > 0)*np.sum(abs(A[:, M-m])**2))) for m in range(M+1)]

def spectra():
    out = {}
    for nm in ("pol_k8", "pol_k16"):
        size, c, Om = load(nm); b = gc._core_for(size).basis
        pb = max(b.p) - 5
        rad = [float(np.sqrt(sum(np.sum(abs(c[:, :, b.bubble_idx[(e, n)]])**2) for e in range(len(b.p)) if (e, n) in b.bubble_idx))) for n in range(pb)]
        rad_el = {e: [float(np.linalg.norm(c[:, :, b.bubble_idx[(e, n)]])) for n in range(b.p[e]-5)] for e in range(len(b.p))}
        out[nm] = dict(size=size, Om=Om, k=per_k(c), m=per_m(c), rad=rad, rad_el=rad_el, nodes=list(map(float, b.nodes)))
        print(nm, size, "Om", Om); print(" |c|_k", " ".join("%.2e" % v for v in out[nm]["k"]))
        print(" |c|_m", " ".join("%.1e" % v for v in out[nm]["m"][::4]))
        print(" |c|_bubble n", " ".join("%.2e" % v for v in rad))
        for e in range(len(b.p)): print("  el %2d [%.2f,%.2f]" % (e, b.nodes[e], b.nodes[e+1]), " ".join("%.1e" % v for v in rad_el[e]))
    json.dump(out, open(os.path.join(os.path.dirname(__file__), "res_spectra.json"), "w"), indent=1)

def run_embed():
    out = {}
    cases = [("pol_k16", dict()), ("pol_k16", dict(K=24)), ("pol_k16", dict(M=72)), ("pol_k16", dict(p=14)),
             ("pol_k8", dict()), ("pol_k8", dict(K=16)), ("pol_k8", dict(p=14)), ("pol_k8", dict(M=72))]
    for nm, ch in cases:
        size, c, Om = load(nm); E, p, M, K = map(int, size.split(","))
        Kf, Mf, pf = ch.get("K", K), ch.get("M", M), ch.get("p", p)
        sf = "%d,%d,%d,%d" % (E, pf, Mf, Kf); t = time.time()
        T = None; terr = 0
        if pf != p: T, terr = radial_map(size, sf)
        cf = embed(c, K, M, Kf, Mf, T)
        R = res_c(cf, Om, sf)
        mask = split(R, K, M)
        if pf != p:   # old index set in radial = image of coarse test space: project R onto span(T) columns
            Q, _ = np.linalg.qr(T)             # fine-coefficient space; test pairing uses the same basis dual -> approx
            Rin = R @ (Q @ Q.T)
            Rout = R - Rin
        else:
            Rin = np.where(mask, R, 0); Rout = np.where(mask, 0, R)
        rec = dict(size=sf, total=float(np.linalg.norm(R)), inside=float(np.linalg.norm(Rin)), outside=float(np.linalg.norm(Rout)),
                   out_k=per_k(Rout), out_m=per_m(Rout)[::1], T_err=float(terr), sec=time.time()-t)
        C = gc._core_for(sf); b = C.basis
        owner = np.array([b.elem_of(j) for j in range(b.n)])
        rec["out_el"] = [float(np.linalg.norm(Rout[:, :, owner == e])) for e in range(owner.max()+1)]
        key = "%s->%s" % (nm, sf); out[key] = rec
        print(key, "total %.3e inside %.3e OUTSIDE %.3e (Terr %.1e, %.0fs)" % (rec["total"], rec["inside"], rec["outside"], terr, rec["sec"]))
        print("   out_k", " ".join("%.1e" % v for v in rec["out_k"]))
        print("   out_m(every 4)", " ".join("%.1e" % v for v in rec["out_m"][::4]))
        print("   out_el", " ".join("%.1e" % v for v in rec["out_el"]), flush=True)
    json.dump(out, open(os.path.join(os.path.dirname(__file__), "res_embed.json"), "w"), indent=1)

if __name__ == "__main__":
    {"spectra": spectra, "embed": run_embed}[sys.argv[1]]()

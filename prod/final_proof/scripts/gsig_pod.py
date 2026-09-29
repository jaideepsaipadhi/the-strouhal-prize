"""B7b / doc 100: full gamma_Sigma (sin^2_min) certificate driver (pod).
  python3 gsig_pod.py A [nproc]                    stage A: all 29 elements, N_e = max(12, 2 p_e), JT = 60
  python3 gsig_pod.py B LAM LAMR [nproc] [m0 m1]   stage B: certify (LAM, LAMR) for every m in [m0, m1] (default 0..603)
Outputs in ../cert/gsig/ : elem_*.npz, cert_B.json, cert_B.log."""
import sys, os, json, time
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'cert', 'gsig')
P = [44, 44, 44] + [64]*17 + [57, 48, 42, 37, 33, 30, 19, 18, 5]
JT = 60

def jobA(E):
    import gsig_elem
    return gsig_elem.run(E, max(12, 2*P[E]), JT, OUT)

def jobB(args):
    m0, m1, LAM, LAMR = args
    import gsig_cert
    lay = gsig_cert.Layout(OUT); res = []
    for m in range(m0, m1+1):
        ok, info = gsig_cert.certify(lay, m, LAM, LAMR)
        res.append((m, bool(ok), {k: str(v) for k, v in info.items()}))
    return res

if __name__ == '__main__':
    sys.path.insert(0, HERE); os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    if sys.argv[1] == 'A':
        npr = int(sys.argv[2]) if len(sys.argv) > 2 else 29
        order = sorted(range(29), key=lambda e: -P[e])
        with Pool(npr) as pool:
            for fn in pool.imap_unordered(jobA, order): print(fn, '%.0f s' % (time.time()-t0), flush=True)
    else:
        LAM = float(sys.argv[2]); LAMR = float(sys.argv[3])
        npr = int(sys.argv[4]) if len(sys.argv) > 4 else 64
        m0, m1 = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, 603)
        ms = list(range(m0, m1+1)); ch = max(1, len(ms)//(2*npr))
        chunks = [(ms[i], ms[min(i+ch, len(ms))-1], LAM, LAMR) for i in range(0, len(ms), ch)]
        allres = []
        with Pool(npr) as pool:
            for r in pool.imap_unordered(jobB, chunks):
                allres += r
                for m, ok, info in r:
                    if not ok or m % 50 == 0: print('m=%d %s %s' % (m, 'CERT' if ok else 'FAIL', info), flush=True)
        allres.sort()
        bad = [m for m, ok, _ in allres if not ok]
        summ = dict(LAM=LAM, LAMR=LAMR, sin2_lower=LAM*(1-LAMR), m_range=[m0, m1], n_certified=len(allres)-len(bad),
                    failures=bad, time_s=time.time()-t0, rows={m: info for m, ok, info in allres})
        json.dump(summ, open(os.path.join(OUT, 'cert_B_%d_%d.json' % (m0, m1)), 'w'), indent=1)
        print('# RESULT m in [%d,%d]: sin^2 >= %.6f (LAM %.6g, LAMR %.6g); certified %d/%d; failures %s; %.0f s'
              % (m0, m1, LAM*(1-LAMR), LAM, LAMR, len(allres)-len(bad), len(allres), bad, time.time()-t0))

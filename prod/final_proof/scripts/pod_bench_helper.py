"""pod_bench_helper.py -- helper for pod_bench.sh (74_CERTINV2_V2.md Sec.3).  Pure numpy/scipy + certinv2.py.

  python3 pod_bench_helper.py info                       machine / BLAS description
  python3 pod_bench_helper.py blas T                     sustained DGEMM and LU GF/s in THIS process (set the
                                                         *_NUM_THREADS env vars to T before starting python)
  python3 pod_bench_helper.py blasmp P                   P concurrent processes (T threads each from env), each DGEMM 3000^3: aggregate GF/s
  python3 pod_bench_helper.py cal N W T [--limit GB] [--near d] [--diag 4.0]   (--diag 2.05: ill-conditioned, k=0-like)
        certinv2 on a synthetic SE-like radial chain with n ~ N (4 interior nodes per element, one interface node,
        m_ang chosen from N), W fork workers x T BLAS threads; reports time, peak RSS of the whole process tree
        (sampled PSS: shared pages split between processes), the bound, a float LOWER value
        (exact row sum of the argmax row of L^-1 via one sparse solve), bound/lower, c_F, and the model flop rate.
        The job is killed if the tree RSS exceeds --limit (default 60 GB).
Every mode prints one line starting with 'RESULT ' (JSON) for the summary table.
"""
import os, sys, time, json, threading, signal, math


def tree_rss_gb(root):
    """sum of PSS (fallback VmRSS) over root and all descendants (GB)."""
    kids = {}
    for p in os.listdir('/proc'):
        if not p.isdigit(): continue
        try:
            with open('/proc/%s/stat' % p) as f: st = f.read()
            ppid = int(st[st.rindex(')') + 2:].split()[1]); kids.setdefault(ppid, []).append(int(p))
        except Exception:
            pass
    tot = 0; stack = [root]
    while stack:
        q = stack.pop(); stack.extend(kids.get(q, []))
        try:                                   # PSS (shared pages split between sharers); VmRSS as fallback
            with open('/proc/%d/smaps_rollup' % q) as f:
                for ln in f:
                    if ln.startswith('Pss:'): tot += int(ln.split()[1]); break
        except Exception:
            try:
                with open('/proc/%d/status' % q) as f:
                    for ln in f:
                        if ln.startswith('VmRSS:'): tot += int(ln.split()[1]); break
            except Exception:
                pass
    return tot/1e6


class Sampler(threading.Thread):
    def __init__(self, limit_gb, dt=0.5):
        super().__init__(daemon=True); self.peak = 0.0; self.limit = limit_gb; self.dt = dt; self.stop = False
        self.killed = False

    def run(self):
        me = os.getpid()
        while not self.stop:
            r = tree_rss_gb(me); self.peak = max(self.peak, r)
            if self.limit and r > self.limit:
                self.killed = True
                print('RESULT ' + json.dumps(dict(mode='cal', error='tree RSS %.1f GB > limit %.1f GB: killed' % (r, self.limit))),
                      flush=True)
                os.killpg(os.getpgrp(), signal.SIGKILL)
            time.sleep(self.dt)


def info():
    import numpy as np, platform
    d = dict(mode='info', python=platform.python_version(), numpy=np.__version__, cpus=os.cpu_count())
    try:
        import scipy; d['scipy'] = scipy.__version__
    except Exception:
        pass
    try:
        import threadpoolctl; d['blas'] = [(i.get('internal_api'), i.get('version'), i.get('num_threads'), i.get('architecture'))
                                           for i in threadpoolctl.threadpool_info()]
    except Exception as e:
        d['blas'] = 'threadpoolctl missing (%s); workers inherit *_NUM_THREADS' % e
    try:
        with open('/proc/meminfo') as f: d['MemTotal_GB'] = int(f.readline().split()[1])/1e6
    except Exception:
        pass
    print('RESULT ' + json.dumps(d))


def _timeit(fn, flop, tmin):
    fn(); reps = 0; t0 = time.perf_counter()                       # warm-up excluded
    while True:
        fn(); reps += 1; t = time.perf_counter() - t0
        if t >= tmin and reps >= 2: return reps*flop/t/1e9


def blas(T, tmin=8.0):
    import numpy as np, scipy.linalg as sla
    n = 3000 if T == 1 else 6000 if T <= 16 else 10000
    rng = np.random.default_rng(0); A = rng.standard_normal((n, n)); B = rng.standard_normal((n, n))
    g = _timeit(lambda: A @ B, 2.0*n**3, tmin)
    # certinv2-shaped GEMM: (n_e x n_e) @ (n_e x g), n_e = 2g
    ne, gg = (2400, 1200) if T <= 16 else (6000, 3000)
    Z = rng.standard_normal((ne, ne)); C = rng.standard_normal((ne, gg))
    gs = _timeit(lambda: Z @ C, 2.0*ne*ne*gg, tmin)
    lu = _timeit(lambda: sla.lu_factor(A, check_finite=False), 2.0/3*n**3, tmin)
    print('RESULT ' + json.dumps(dict(mode='blas', T=T, n=n, gemm_GF=g, gemm_shape='%dx%dx%d' % (ne, ne, gg), gemm_shape_GF=gs,
                                      lu_GF=lu)), flush=True)


def _mp_gemm(q):
    import numpy as np
    n = 3000; A = np.random.default_rng(os.getpid()).standard_normal((n, n))
    A @ A; t0 = time.perf_counter(); r = 0
    while time.perf_counter() - t0 < 8.0: A @ A; r += 1
    q.put(r*2.0*n**3/(time.perf_counter() - t0)/1e9)


def blasmp(P):
    import multiprocessing as mp
    q = mp.Queue(); ps = [mp.Process(target=_mp_gemm, args=(q,)) for _ in range(P)]
    t0 = time.time(); [p.start() for p in ps]; r = [q.get() for _ in ps]; [p.join() for p in ps]
    print('RESULT ' + json.dumps(dict(mode='blasmp', P=P, T=int(os.environ.get('OPENBLAS_NUM_THREADS', '0') or 0),
                                      aggregate_GF=sum(r), per_proc_GF_min=min(r), per_proc_GF_max=max(r))), flush=True)


def cal(N, W, T, limit=60.0, near=1, diag=4.0):
    try: os.setpgrp()
    except Exception: pass
    smp = Sampler(limit); smp.start()
    here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
    import numpy as np, scipy.sparse.linalg as spla
    import certinv2 as C
    q = 4                                                # n_e/b = 4 (production 47 block: 6425/1908 = 3.4)
    ma = min(1000, int(max(24, round(3.0*math.sqrt(N)))))  # interface block b = m_ang: 2e4->424, 5e4->671, 1e5->949
    E = max(3, int(round(N/((q + 1)*ma))))
    t0 = time.time(); L, P, w = C.synth_chain(E, q, ma, pe=0.9, diag=diag); tb = time.time() - t0
    n = L.shape[0]
    try:
        c = C.certify2(L, P, w, near=near, workers=W, blas=T, mem_GB=0.8*limit)
    except C.Fail as ex:
        print('RESULT ' + json.dumps(dict(mode='cal', n=n, error='Fail: %s' % ex))); return
    # float lower value: exact row sum of the argmax row (one sparse solve with L^T, natural order = banded)
    t1 = time.time(); lower = None
    try:
        if n > float(os.environ.get('LOWER_MAX_N', '2.5e5')): raise RuntimeError('n > LOWER_MAX_N: lower value skipped')
        a = eval(c['argmax']); kind, blk, k = a
        if kind == 'I': r = P['elems'][blk][k]
        else: r = P['iface'][blk][k]
        lu = spla.splu(L.T.tocsc(), permc_spec='NATURAL'); er = np.zeros(n); er[r] = 1.0
        y = lu.solve(er); lower = float((np.abs(y)*w).sum()/w[r]); del lu
    except Exception as ex:
        lower = None; print('lower value failed: %s' % ex, file=sys.stderr)
    tl = time.time() - t1
    s = ma/2.0
    md = C.model(n, s, E, near, rho=c['rows_refined']/max(1, c['rows_elem']))
    smp.stop = True; time.sleep(0.6)
    out = dict(mode='cal', diag=diag, n=n, E=E, b=ma, ne=int(c['ne_max']), nG=c['nG'], W=c['workers'], T=T, t=c['t'],
               t_pass1=c['t_pass1'], t_iface=c['t_iface'], t_pass2=c['t_pass2'], t_build=tb, t_lower=tl,
               peak_tree_GB=smp.peak, peak_parent_GB=c['peak_GB'], worker_GB_model=c['worker_GB_model'],
               bound=c['bound'], lower=lower, ratio=(c['bound']/lower if lower else None), cF=c['cF'],
               refined='%d/%d' % (c['rows_refined'], c['rows_elem']),
               model_flop=(md or {}).get('flop'), model_GFs=((md['flop']/c['t']/1e9) if md else None))
    print('RESULT ' + json.dumps(out), flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'info': info()
    elif a[0] == 'blas': blas(int(a[1]))
    elif a[0] == 'blasmp': blasmp(int(a[1]))
    elif a[0] == 'cal':
        lim = float(a[a.index('--limit') + 1]) if '--limit' in a else 60.0
        nr = int(a[a.index('--near') + 1]) if '--near' in a else 1
        dg = float(a[a.index('--diag') + 1]) if '--diag' in a else 4.0
        cal(float(a[1]), int(a[2]), int(a[3]), lim, nr, dg)
    else:
        raise SystemExit(__doc__)

import numpy as np, subprocess, os, time, sys
f = os.environ.get('ARNF', '/tmp/arn.bin'); raw = np.fromfile(f, dtype=np.int64, count=10); nb, NM, M = int(raw[0]), int(raw[2]) + 1, int(raw[5])
ny = nb * NM; tot = os.path.getsize(f) // 8; off = tot - 2 * ny
def matvec(v):   # one period of the homogeneous linearised map
    d = np.memmap(f, dtype=np.float64, mode='r+'); d[off:off + ny] = v.real; d[off + ny:] = v.imag; d.flush(); del d
    subprocess.run([os.environ.get('ARNEXE', '/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ6c'), f, '/tmp/arnW_c.bin'], capture_output=True)
    w = np.fromfile('/tmp/arnW_c.bin').reshape(M, 2, ny)[-1]; return w[0] + 1j * w[1]
perm = np.load(f + '.perm.npy'); m_ = np.tile(np.arange(NM), nb)
rng = np.random.default_rng(3); v = (rng.standard_normal(ny) + 1j * rng.standard_normal(ny)) * np.exp(-m_ / 4.0); v[m_ == 0] = v[m_ == 0].real
kmax = int(sys.argv[1]); V = [v / np.linalg.norm(v)]; Hm = np.zeros((kmax + 1, kmax), complex); t0 = time.time()
for j in range(kmax):
    w = matvec(V[j])
    for i in range(j + 1): Hm[i, j] = np.vdot(V[i], w); w = w - Hm[i, j] * V[i]
    Hm[j + 1, j] = np.linalg.norm(w); V.append(w / Hm[j + 1, j])
    ev = np.linalg.eigvals(Hm[:j + 1, :j + 1]); ev = ev[np.argsort(-abs(ev))]
    print('k=%d (%.0fs): |mu| ' % (j + 1, time.time() - t0) + ' '.join('%.4f' % abs(e) for e in ev[:6]) + '   mu1 = %.4f%+.4fi' % (ev[0].real, ev[0].imag), flush=True)
np.savez(os.environ.get('ARNOUT', '/tmp/arnoldi.npz'), H=Hm, V=np.array(V))

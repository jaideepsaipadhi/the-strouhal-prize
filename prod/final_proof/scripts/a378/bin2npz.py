"""889: convert probe .bin triplets (r,c,v) to the A11_/A21f_/A22_/A12_%02d.npz files galred reads.
usage: python bin2npz.py NAME K TRIM     (NAME in A11,A21f,A22,A12; TRIM absolute, 0 = keep all)"""
import sys, glob, numpy as np, scipy.sparse as sp
name, k, trim = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
d = '/tmp/gam/probe/'
meta = np.load(d + ('A11meta.npy' if name in ('A11', 'A21f') else 'A22meta.npy')); ni, no = int(meta[0]), int(meta[1])
shape = {'A11': (ni, ni), 'A21f': (no, ni), 'A22': (no, no), 'A12': (ni, no)}[name]
dt = [('r', '<i4'), ('c', '<i4'), ('v', '<c8')]
a = np.concatenate([np.fromfile(f, dtype=dt) for f in sorted(glob.glob(d + '%s_k%d_p*.bin' % (name, k)))])
M = sp.coo_matrix((a['v'].astype(complex), (a['r'], a['c'])), shape=shape).tocsr(); M.sum_duplicates()
if trim > 0: M.data[np.abs(M.data) < trim] = 0; M.eliminate_zeros()
sp.save_npz(d + '%s_%02d.npz' % (name, k), M); print(name, k, M.shape, M.nnz, '%.0f/row' % (M.nnz / M.shape[0]))

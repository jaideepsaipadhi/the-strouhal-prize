"""921: sums of the second bounds of the 35 solutions (output of solutions.py), by harmonic and by solution, next to the first bounds of 915 ; and what they would mean for the last inequality (not used in the proof).
usage: sum921.py OUT0.npz OUT1.npz ...      for harmonics that are missing the first bound is used (marked with *)"""
import os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__))
beta = np.load(H + '/../../a909/beta916.npz')['beta'][:35]
txt = open(H + '/../../a908/run915/final/sumR.txt').read().split('\n')
first = {int(q.split(':')[0]): float(q.split(':')[1]) for q in txt[1].replace('by harmonic: ', '').split()}
first1 = {int(q.split(':')[0]): float(q.split(':')[1]) for q in txt[0].replace('weighted bound of each solution: ', '').split()}
B = {}
for f in sys.argv[1:]:
    z = np.load(f)
    for k in z.files:
        if k[0] == 'b':
            i, h = map(int, k[1:].split('_'))
            B[i, h] = beta[i] ** .5 * (z[k][0] + z[k][1])
tot = 0
print('harmonic   second bound   first bound   number of solutions')
for h in range(12):
    v = [B[i, h] ** 2 for i in range(35) if (i, h) in B]
    full = len(v) == 35
    s = sum(v) ** .5
    print('%5d   %11.3e   %11.2e   %d%s' % (h, s, first[h], len(v), '' if full else '  * (first bound used)'))
    tot += s * s if full else first[h] ** 2
print('sum of the harmonics 0 to 11, r < R_e: %.5f' % tot ** .5)
hi = .0013
R2 = (tot + hi ** 2) ** .5 + .0056
print('with the harmonics 12 and higher (first bound %.4f) and the region beyond R_e (%.4f): R <= %.5f   (first bound 0.1371)' % (hi, .0056, R2))
s = [sum(B[i, h] ** 2 for h in range(12) if (i, h) in B) ** .5 for i in range(35)]
print('by solution (second|first): ' + ' '.join('%d:%.1e|%.1e' % (i, s[i], first1[i]) for i in range(35)))
N = 6.512e5
for F in (2.04e-7, 1.55e-7):
    for R in (.1374, R2 * 1.00125):
        b = N / (1 - R) ** 2
        print('|F| = %.3g , R = %.4f : b = %.3g , 4 b |F| = %.3f' % (F, R, b, 4 * b * F))

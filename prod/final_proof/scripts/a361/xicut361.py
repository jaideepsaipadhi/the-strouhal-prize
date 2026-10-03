"""defect of N_f restricted to border moments with xi <= cut (rows and cols), from far361_n*.npz. IND."""
import sys, numpy as np, ast
sys.path.insert(0, 'a322'); from base322 import M
nrm = lambda A: float(np.max(np.abs(A).sum(1))) if A.size else 0.
for n in (40, 80, 160):
    Z = np.load(f'a361/far361_n{n}.npz'); lab = [ast.literal_eval(s) for s in Z['lab']]
    rl = [l for l in lab if not (l[0] != 0 and l[1] == 'tr')]
    xv = lambda l: 0. if l[1] == 'tr' else M.xi[l[1]]
    out = []
    for cut in (0.05, 0.2, 1.0, 5.0, 1e9):
        ci = [i for i, l in enumerate(lab) if xv(l) <= cut]; ri = [i for i, l in enumerate(rl) if xv(l) <= cut]
        out.append(f"xi<={cut:g}: |N|={nrm(Z['Nf'][np.ix_(ri, ci)]):.3g} defect={nrm((Z['Nc']-Z['Nf'])[np.ix_(ri, ci)]):.3g} (nb {len(ci)})")
    print(n, ' | '.join(out))
print('xi range', M.xi.min(), M.xi.max(), len(M.xi))

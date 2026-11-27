import os, numpy as np
__file__='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/yest.py'; exec(open('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/yest.py').read().split('rows = []')[0])
r = 50.0; e = 1e-3
F0 = fields_at(r); Fp = fields_at(r + e); Fm = fields_at(r - e)
g2 = {'__file__': g['__file__']}
k = 1; mth = np.fft.fftfreq(NTH, 1 / NTH)
o = g['sample'](r * np.cos(th), r * np.sin(th)); op = g['sample']((r+e)*np.cos(th),(r+e)*np.sin(th)); om_ = g['sample']((r-e)*np.cos(th),(r-e)*np.sin(th))
P = o[k][0]; Pr = (op[k][0] - om_[k][0]) / (2 * e); Prr = (op[k][0] - 2 * P + om_[k][0]) / e**2
Pth = np.fft.ifft(1j * mth * np.fft.fft(P)); Ptt = np.fft.ifft(-(mth**2) * np.fft.fft(P))
lap = Prr + Pr / r + Ptt / r**2
Z, ur, ut = F0[k][0], F0[k][1], F0[k][2]
print('Z vs -lapP', np.abs(Z + lap).max() / np.abs(Z).max(), ' Z vs lapP', np.abs(Z - lap).max() / np.abs(Z).max())
print('ur vs Pth/r', np.abs(ur - Pth / r).max() / np.abs(ur).max(), ' ur vs -Pth/r', np.abs(ur + Pth / r).max() / np.abs(ur).max())
print('ut vs -Pr', np.abs(ut + Pr).max() / np.abs(ut).max(), ' ut vs Pr', np.abs(ut - Pr).max() / np.abs(ut).max())
print('K', K, 'Om', Om, 'NTT', NTT, 'tt', tt.shape, 'th', th.shape, 'keys', sorted(F0.keys())[:3])

import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load('/tmp/mnorm_x.npy'); f=x[sl['F']]; sh=[s for k,s,_ in F.KEYS if k=='F'][0] if hasattr(F,'KEYS') else None
print(sh, f.size)
f=f.reshape(sh); e_t=(f**2).sum(1); e_r=(f**2).sum(0)
print('time energy: top steps',np.argsort(-e_t)[:8], 'frac top8 %.3f'%(np.sort(e_t)[-8:].sum()/e_t.sum()))
print('radial energy: top idx',np.argsort(-e_r)[:8],'frac top3 %.3f'%(np.sort(e_r)[-3:].sum()/e_r.sum()), 'Nr',sh[1])
ft=np.abs(np.fft.rfft(f,axis=0))**2; print('time-freq energy frac in top-half freqs %.3f'%(ft[ft.shape[0]//2:].sum()/ft.sum()))
d1=np.diff(f,axis=0); print('roughness |df|/|f| %.3f'%(np.linalg.norm(d1)/np.linalg.norm(f)))

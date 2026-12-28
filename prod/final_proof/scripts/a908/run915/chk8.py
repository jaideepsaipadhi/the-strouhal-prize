# stage 1 of harmonic 0 for one solution, stored for a closer look
exec(open('/tmp/w915/chk3.py').read().split("g,ax,G=run(PAR[I0].copy());")[0])
g,ax,G=run(PAR[I0].copy());np.savez('/tmp/w915/g0.npz',g=g.astype(np.float32),ax=ax,kn=kn,jx=G['jx'],i0=G['i0'],t=G['t'],B0=G['BR'][0].astype(float),RT=RT.astype(float));print('stored',g.shape,abs(ax).max())

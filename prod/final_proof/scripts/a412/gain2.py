exec(open('gain.py').read().split("nr=lambda")[0])
nr=lambda A: np.sqrt((abs(A[:,1:8])**2).sum())
YS=np.load('/tmp/phallS.npy'); ex=[YS[n] for n in range(1,NST+1)]
Qx=strip(ex); print('strip(exact states): |Q-Qe|/|Qe| %.3e'%(nr(Qx-Qe)/nr(Qe)), [round(abs(Qx[n,1]-Qe[n,1]),4) for n in (5,20,41,82)],flush=True)

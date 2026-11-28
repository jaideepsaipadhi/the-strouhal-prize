exec(open('gain.py').read().split("nr=lambda")[0])
nr=lambda A: np.sqrt((abs(A[:,1:8])**2).sum())
Q1=strip(disc(Qe)); print('DOV=%s strip(disc(Qe)): |Q1-Qe|/|Qe| %.3e'%(os.environ.get('DOV'),nr(Q1-Qe)/nr(Qe)),flush=True)

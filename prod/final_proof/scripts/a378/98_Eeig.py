q=rkb(np.random.default_rng(41).standard_normal(R.N),KS);Q=[q/h1(q)];m=24;H=np.zeros((m+1,m))
for j in range(m):
    w=Bb(Q[j])
    for _ in range(2):
        for i in range(j+1):
            c=Q[i]@HG.G_red(w);H[i,j]+=c;w=w-c*Q[i]
    H[j+1,j]=h1(w);Q.append(w/H[j+1,j])
    if j%4==3:
        ev=np.linalg.eigvals(H[:j+1,:j+1]);print(j+1,'ritz |.| of E:',np.sort(np.abs(ev))[::-1][:8].round(4),flush=True)
np.save('/tmp/gam/E_H.npy',H);np.save('/tmp/gam/E_Q.npy',np.array(Q))

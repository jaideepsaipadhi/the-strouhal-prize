import os,sys
exec(open('w_s1.py').read().split('F = sample_chunked')[0].replace("os.environ.setdefault('GAL_R', '180')","os.environ.setdefault('GAL_R', os.environ.get('RR','180'))"))
h=0.02
print('orbit',ORB.split('/')[-1])
for x in [3,5,10,15,20,30,40,60,80]:
    if x>float(os.environ.get('RR','180'))-15: break
    worst0=worst1=0; sc0=sc1=0
    for y in [0.3,1.0,2.0,3.5]:
        pts=np.array([[x,y],[x+h,y],[x-h,y],[x,y+h],[x,y-h]]); o=sample(pts[:,0],pts[:,1])
        lap=lambda k:(o[k][1][1]+o[k][1][2]+o[k][1][3]+o[k][1][4]-4*o[k][1][0])/h**2
        P,Z,U,V,Zx,Zy=[a[0] for a in o[0]]
        Sr=sum(2*np.real(o[k][2][0]*np.conj(o[k][4][0])+o[k][3][0]*np.conj(o[k][5][0])) for k in range(1,K+1))
        r0=np.real(U*Zx+V*Zy)+Sr-nu*np.real(lap(0)); worst0=max(worst0,abs(r0)); sc0=max(sc0,abs(np.real(U*Zx)),abs(nu*np.real(lap(0))))
        conv=sum(o[j][2][0]*o[1-j][4][0]+o[j][3][0]*o[1-j][5][0] for j in range(-K,K+1) if abs(1-j)<=K)
        r1=1j*Om*o[1][1][0]+conv-nu*lap(1); worst1=max(worst1,abs(r1)); sc1=max(sc1,abs(Om*o[1][1][0]))
    print('x=%3d  k0 resid/scale %.2e   k1 resid/scale %.2e'%(x,worst0/sc0,worst1/sc1))

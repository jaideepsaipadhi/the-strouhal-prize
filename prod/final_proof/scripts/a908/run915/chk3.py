# weak rows of harmonic 0 from the strong form, for the solution I0, in the range of this run ; parts: explicit only, spline only
I0=int(os.environ.get('I0','0'));cc=np.ascontiguousarray;d=ctypes.c_double;I_=ctypes.c_int
def run(par,useC=True):
    P0=PAR[I0].copy();PAR[I0]=par;Z0=[(np.zeros_like(Z[0][:1]) if not useC else Z[0][I0:I0+1],Z[1],Z[2],Z[3]) for Z in ZA]
    GC=[]
    for a,Z in enumerate(ZA):
        C=coefs(Z,I0,True) if useC else (coefs((np.zeros((I0+1,)+Z[0].shape[1:]),Z[1],Z[2],Z[3]),I0,True)+1e-300);C=C if abs(C).max()>1e-290 else C+1e-30;GC.append(O.group(dict(PD=PD,rc=-1.,nxi=Z[3],rk=Z[2],c=C[None],w=np.zeros(1))))
    GM=[grp(('m',a),Z,I0,False) for a,Z in enumerate(ZM)];pc,pm=pack(GC),pack(GM);XTc=np.zeros((1,)+XT.shape);MXc=np.zeros((1,)+MX.shape);XTc[:,:,:,5:15]=XKA[None];XTc[...,20]=XT[None,...,20];XTc[...,15:20]=np.tensordot(PAR[[I0]],XTT,1);PQc=cc(np.stack([sum(PAR[I0,j]*WT[j].PQ.astype(float) for j in range(NW))]));PAc=np.zeros((1,3,9,6));Gr=[np.zeros((2,NE*m,M2),np.float32)];Gp=(P_*1)(Gr[0].ctypes.data);er=np.zeros((1,1,NE,nx));ax=np.zeros((1,1,NE*m,4));axe=np.zeros((1,1,NE,2));out=np.zeros((1,1,NE,nx));fe=np.zeros((1,1,2,m,M2));rh=np.array(RH);ko=np.array([0],np.int32);NG=np.full(1,NE,np.int32);fc=np.full(1,-1,np.int32);dOm=cc(WF[[I0]])
    cso.rgcert(I_(m),I_(nx),I_(NE),ptr(O.xg),ptr(cc(RT)),ptr(cc(RHO)),ptr(cc(S2)),ptr(cc(C2)),ptr(O.ET),ptr(cc(EA)),ptr(cc(EL)),ptr(cc(SA)),ptr(cc(CA)),ptr(cc(MR)),ptr(cc(MA)),ptr(O.ME),ptr(cr),I_(1),ptr(rh),I_(O.wk.nlow),I_(len(O.G)),ptr(gA[0]),gA[1],ptr(cc(XT)),ptr(PQ),ptr(cc(MX)),ptr(ab(PQ)),I_(1),I_(len(ZA)),ptr(pc[0]),pc[1],ptr(XTc),ptr(PQc),ptr(MXc),ptr(PAc),I_(len(ZM)),ptr(pm[0]),pm[1],ptr(CHI),ptr(CHM),d(Om),ptr(dOm),I_(1),ptr(ko),ptr(NG),Gp,ptr(er),ptr(ax),ptr(axe),ptr(out),ptr(fe),ptr(fc),ptr(O.R),ptr(rl),ptr(w_),I_(0),ptr(lw),d(Lam),d(600.),d(1.),d(0.))
    PAR[I0]=P0;return Gr[0][0].astype(float),ax[0,0],GC[0]
def rows(g,ax,G):
    h=np.diff(kn);wx=np.tile(w_,nx)/(2*nx);jx=G['jx'];n_=G['NX']-PD;C=np.zeros((G['NX'],nx*m));RTf=RT.astype(float)
    for n in range(nx): C[jx[n]:jx[n]+PD+1,n*m:n*m+m]+=G['BX'][0][n].astype(float).T
    Cx0=np.zeros(G['NX']);Cx1=np.zeros(G['NX']);Cx0[0],Cx0[1]=-PD*n_,PD*n_;Cx1[-2],Cx1[-1]=-PD*n_,PD*n_;R=np.zeros((G['NR'],G['NX']));B=G['BR'][0].astype(float)
    for e in range(NE):
        i0=G['i0'][e];w=(w_*h[e]/2)[:,None];gg=RTf[e,:,12];t0_=1/(RTf[e,:,2]+RTf[e,:,7]*gg);t1=1/(RTf[e,:,2]+RTf[e,:,7]*gg*np.cosh(gg));v=((g[e*m:e*m+m]*wx)@C.T);a=ax[e*m:e*m+m];v=v-np.outer(a[:,0]*t0_,Cx0)+np.outer(a[:,2]*t1,Cx1);R[i0:i0+PD+1]+=(B[e]*w).T@v
    lo=G['i0'][0]+PD;hi=G['i0'][-1];return R[lo:hi+1,1:-1],np.exp(np.array([G['t'][i+1:i+PD+1].mean() for i in range(lo,hi+1)]))
g,ax,G=run(PAR[I0].copy());R,r=rows(g,ax,G);r_n=np.exp((kn[:-1,None]+np.diff(kn)[:,None]*(1+s_)/2).ravel())
g2,ax2,G2=run(PAR[I0].copy(),False);R2,_=rows(g2,ax2,G2);g3,ax3,G3=run(0*PAR[I0]);R3,_=rows(g3,ax3,G3)
for lo,hi in zip(np.geomspace(r[0],r[-1],9)[:-1],np.geomspace(r[0],r[-1],9)[1:]):
    q=(r>=lo)&(r<=hi);p=(r_n>=lo)&(r_n<=hi);print('%.0f-%.0f: max|g| %.1e (explicit alone %.1e, splines alone %.1e) ; rows %.1e (explicit alone %.1e, splines alone %.1e)'%(lo,hi,abs(g[p]).max(),abs(g2[p]).max(),abs(g3[p]).max(),abs(R[q]).max(),abs(R2[q]).max(),abs(R3[q]).max()))

# nodal values of rgcert against the polarisation of rgblock on the cells of this run
I=[1];nb=1;s=1e-3;i=1;GC=[grp(('c',a),Z,i,True) for a,Z in enumerate(ZA)];GM=[grp(('m',a),Z,i,False) for a,Z in enumerate(ZM)];pc,pm=pack(GC),pack(GM);nk=len(KS);cc=np.ascontiguousarray
XTc=np.zeros((1,)+XT.shape);MXc=np.zeros((1,)+MX.shape);XTc[:,:,:,5:15]=XT[None,:,:,5:15];XTc[...,20]=XT[None,...,20];MXc[...,5:15]=MX[None,...,5:15];MXc[...,20]=MX[None,...,20];XTc[...,15:20]=np.tensordot(PAR[I],XTT,1);MXc[...,15:20]=np.tensordot(abs(PAR[I]),MXT,1);PQc=cc(np.stack([sum(PAR[i,j]*WT[j].PQ.astype(float) for j in range(NW))]));PAc=cc(np.stack([ab(q) for q in PQc]))
Gr=[np.zeros((2,NE*m,M2),np.float32) for a in range(nk)];Gp=(P_*nk)(*[g.ctypes.data for g in Gr]);er=np.zeros((1,nk,NE,nx));ax=np.zeros((1,nk,NE*m,4));axe=np.zeros((1,nk,NE,2));out=np.zeros((1,KO+1,NE,nx));fe=np.zeros((1,nk,2,m,M2));d=ctypes.c_double;I_=ctypes.c_int;rh=np.array(RH);ko=np.array(KS,np.int32);dOm=cc(WF[I]);NG=np.full(nk,NE,np.int32)
t1=time.time();cso.rgcert(I_(m),I_(nx),I_(NE),ptr(O.xg),ptr(cc(RT)),ptr(cc(RHO)),ptr(cc(S2)),ptr(cc(C2)),ptr(O.ET),ptr(cc(EA)),ptr(cc(EL)),ptr(cc(SA)),ptr(cc(CA)),ptr(cc(MR)),ptr(cc(MA)),ptr(O.ME),ptr(cr),I_(len(rh)),ptr(rh),I_(O.wk.nlow),I_(len(O.G)),ptr(gA[0]),gA[1],ptr(cc(XT)),ptr(PQ),ptr(cc(MX)),ptr(ab(PQ)),I_(1),I_(len(ZA)),ptr(pc[0]),pc[1],ptr(XTc),ptr(PQc),ptr(MXc),ptr(PAc),I_(len(ZM)),ptr(pm[0]),pm[1],ptr(CHI),ptr(CHM),d(Om),ptr(dOm),I_(nk),ptr(ko),ptr(NG),Gp,ptr(er),ptr(ax),ptr(axe),ptr(out),ptr(fe),ptr(fc),ptr(O.R),ptr(rl),ptr(w_),I_(KO),ptr(lw),d(Lam),d(600.),d(1.),d(0.));print('kernel %.1fs'%(time.time()-t1))
g0=O.G;P0=O.wk.PQ.copy();X0=O.T[9].copy();R=[]
import copy
for sg in (1,-1):
    O.G=g0+[dict(g,D={q:sg*s*v for q,v in g['D'].items()}) for g in GC];O.wk.PQ=P0+sg*s*PQc[0];O.T[9]=X0.copy();O.T[9][:,:,15:20]+=sg*s*XTc[0][:,:,15:20];r=O.stage1(KS,0,NE,Om+sg*s*WF[i]);R.append((r[0]+1j*(r[1] if r[1] is not None else 0),O.ax.copy()))
O.G=GM;O.wk.PQ=P0;O.T[9]=X0;r=O.stage1(KS,0,NE,0.,FLAGS=3);gv=r[0]+1j*(r[1] if r[1] is not None else 0);av=O.ax.copy();O.G=g0
g=(R[0][0]-R[1][0])/(2*s)-gv;a=(R[0][1]-R[1][1])/(2*s)-av
for q,k in enumerate(KS):
    if g.shape[1]<Gr[q].shape[1]: continue
    G_=Gr[q][0]+1j*Gr[q][1];A_=ax[0,q][:,0::2]+1j*ax[0,q][:,1::2];print('k=%d: largest value %.2e , largest difference %.1e ; axis data %.2e , difference %.1e ; error bounds: %.1e (rgc) %.1e (rg)'%(k,abs(g[q]).max(),abs(G_-g[q]).max(),abs(a[q]).max(),abs(A_-a[q]).max(),er[0,q].max(),r[2][q].max()))

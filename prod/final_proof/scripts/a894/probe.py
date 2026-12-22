"""usage: probe.py s part nparts   (s = parity class: 1 odd k, 0 even k)"""
import sys;from common import *
s,PART,NP=map(int,sys.argv[1:4])
R=Reduced(SPEC%1,r_d=8.0,M_in=96,n=40,s=1.2,m0=16);cp,Om=orbit(1);cm=np.zeros_like(cp);cm[1]=cp[1]
C=R.C;V=bases(R)[s];T=testm(V);o=offs(V);n=C.n;nm=2*C.M+1;N=o[-1];print('N',N,flush=True)
fD='%s/D.npy'%OUT
if PART==0 and not os.path.exists(fD):                              # D: diagonal in m, one probe per radial dof
    D=np.zeros((nm,n,n),complex)
    for j in range(n):
        dc=np.zeros_like(cm);dc[2][:,j]=1;a=GJ.jac_array(C,cm,Om,dc,real=False)[2]
        dc=np.zeros_like(cm);dc[1][:,j]=1;D[:,:,j]=a-GJ.jac_array(C,cm,Om,dc,real=False)[1]
    np.save(fD+'.t.npy',D);os.replace(fD+'.t.npy',fD);print('D done',flush=True)
grp={}
for j in range(n): grp.setdefault(id(V[j]),[]).append(j)
dof=np.concatenate([np.full(V[j].shape[1],j) for j in range(n)]);cols=np.arange(N)[PART::NP]
CH=600;t0=time.time()
for ch in range(0,len(cols),CH):
    f='%s/A_s%d_p%d_%05d.npz'%(OUT,s,PART,ch)
    if os.path.exists(f): continue
    r_,c_,v_=[],[],[]
    cc=cols[ch:ch+CH]
    for a in range(0,len(cc),1):
        q=cc[a];j=dof[q];dc=np.zeros_like(cm);dc[1][:,j]=V[j][:,q-o[j]]
        y=GJ.jac_array(C,cm,Om,dc,real=False)[1];z=np.zeros(N,complex)
        for g,J in grp.items():
            Y=T[J[0]].conj().T@y[:,J]
            for i,jj in enumerate(J): z[o[jj]:o[jj+1]]=Y[:,i]
        nz=np.nonzero(z)[0];r_.append(nz.astype(np.int32));c_.append(np.full(len(nz),q,np.int32));v_.append(z[nz])
        if ch==0 and a in (20,100): print('col %d %.2fs/col nnz %d'%(a,(time.time()-t0)/(a+1),len(nz)),flush=True)
    np.savez(f+'.t.npz',r=np.concatenate(r_),c=np.concatenate(c_),v=np.concatenate(v_));os.replace(f+'.t.npz',f);print(ch,'%.0fs'%(time.time()-t0),flush=True)
print('ALLDONE',flush=True)

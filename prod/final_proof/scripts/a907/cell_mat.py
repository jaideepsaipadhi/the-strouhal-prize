"""907: coupled count per unit length with the material multiplier (Lemma M, operator L, constant eps on the cell), frozen station x, all terms included:
 Q(u) = nu|grad u|^2 + int u.Su + eps(|D_t u|^2 - |u.grad U|^2) + eps nu V(u),  V = int d_kU_j d_ju_i d_ku_i - int d_ku_i d_k(u_j d_jU_i).    usage: cell_mat.py eta c0 eps,eps x,x,..."""
from cell import *
class CM(Cell):
    def __init__(s,x,**k):
        super().__init__(x,**k);d=D[x].item();y0,p=d['y'],d['p'];Yc=y0[-1];Y=s.Yq=None
    def fields(s,a0):
        n=s.off[-1];nk=len(s.ks);q=len(s.W);F={c:np.zeros((nk,q,n),complex) for c in ('u1','u2','u1x','u1y','u2x','u2y')}
        for i,k in enumerate(s.ks):
            H=s.B[k%2];a=a0-k*s.kap;J=slice(s.off[i],s.off[i+1]);f0,f1,f2=H[0].T,H[1].T,H[2].T
            F['u1'][i][:,J]=f1;F['u2'][i][:,J]=-1j*a*f0;F['u1x'][i][:,J]=1j*a*f1;F['u1y'][i][:,J]=f2;F['u2x'][i][:,J]=a*a*f0;F['u2y'][i][:,J]=-1j*a*f1
        return F
    def mul(s,c,F):                                                  # (base coefficient c[l](q)) * field, k-convolution
        o=np.zeros_like(F);nk=len(s.ks)
        for l,v in c.items():
            for i in range(nk):
                if 0<=i-l<nk: o[i]+=v[:,None]*F[i-l]
        return o
    def Q(s,a0,eps):
        F=s.fields(a0);A=s.A;U={l:A[l][0] for l in A};Uy={l:A[l][1] for l in A};V={l:A[l][2] for l in A};Vy={l:A[l][3] for l in A};Ux={l:-1j*l*s.kap*U[l] for l in A};Vx={l:-1j*l*s.kap*V[l] for l in A}
        om=(1j*s.ks*Om)[:,None,None];ip=lambda X,Y:np.einsum('kqa,q,kqb->ab',X.conj(),s.W,Y,optimize=True);add=lambda *t:sum(t[1:],t[0])
        Dt=[om*F[c]+s.mul(U,F[c+'x'])+s.mul(V,F[c+'y']) for c in ('u1','u2')];Lu=[s.mul(Ux,F['u1'])+s.mul(Uy,F['u2']),s.mul(Vx,F['u1'])+s.mul(Vy,F['u2'])]     # u.grad U
        S=ip(F['u1'],Lu[0])+ip(F['u2'],Lu[1]);G=[[F['u1x'],F['u1y']],[F['u2x'],F['u2y']]];dU=[[Ux,Uy],[Vx,Vy]]                              # G[i][k]=d_k u_i ; dU[j][k]=d_k U_j
        VG=sum(ip(F_,F_) for F_ in (G[0][0],G[0][1],G[1][0],G[1][1]));T=0
        for i in (0,1):
            for j in (0,1):
                for k in (0,1): T=T+ip(G[i][k],s.mul(dU[j][k],G[i][j]))-ip(G[i][k],s.mul(dU[i][j],G[j][k]))          # second derivatives of U dropped (O(1/w) smaller)
        E=ip(F['u1'],F['u1'])+ip(F['u2'],F['u2']);Q=nu*VG+S+eps*(ip(Dt[0],Dt[0])+ip(Dt[1],Dt[1])-ip(Lu[0],Lu[0])-ip(Lu[1],Lu[1]))+eps*nu*T
        return (Q+Q.conj().T)/2,nu*VG.real,E.real
if __name__=='__main__':
    eta,c0=map(float,sys.argv[1:3]);es=[float(e) for e in sys.argv[3].split(',')];al=np.unique(np.r_[0,.02,.05,.075,.1,.13,.16,.2,.25,.3,.4,.5,.65,.8,1.1])+1e-3
    for x in sys.argv[4].split(','):
        s=CM(x,KH=4,N=20,LS=3);r={e:[] for e in es}
        for a in al:
            for e in es:
                Q,V,E=s.Q(a,e);o=s.off;i0=s.KH;E=E.copy();E[o[i0]:o[i0+1],o[i0]:o[i0+1]]=0;r[e].append(negs(Q-eta*V-c0*E,V))
        print('x=%4s eta %.2f c0 %.3f | '%(x,eta,c0)+' | '.join('eps %.2f: %.3f [last a0 %.2f]'%(e,np.trapezoid(v,al)/np.pi,al[np.array(v)>0].max() if any(v) else 0) for e,v in r.items()),flush=True)
